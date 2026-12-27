// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include <cuda_runtime.h>
#include "device_gas_detail.hpp"

#include <cmath>
#include <cfloat>
#include <cstdint>
#include <cstring>

namespace hundun::detail::device::gas {
namespace {

// Check all indexed accesses once on the host. Image rows are byte packed, so
// do not assume that the host byte buffer itself is suitably aligned.
template<class T>
T read_row(const char *base,int i) noexcept {
  T row;
  std::memcpy(&row,base+sizeof(T)*i,sizeof(T));
  return row;
}

bool valid_span(Span span,int count) noexcept {
  return span.begin>=0 && span.end>=span.begin && span.end<=count;
}

bool valid_terms(const char *base,int count,int limit) noexcept {
  for(int i=0;i<count;++i) {
    const auto term=read_row<Term>(base,i);
    if(term.index<0 || term.index>=limit || !std::isfinite(term.factor)) return false;
  }
  return true;
}

__device__ double weighted_sum(Span span,const Term *terms,const double *x) {
  double sum=0.;
  for(int j=span.begin;j<span.end;++j) sum+=terms[j].factor*x[terms[j].index];
  return sum;
}

__device__ double action(Span span,bool simple,const Term *terms,const double *c) {
  // Repeated factors are separate terms, including two negative trials of A
  // in 2A. The general kinetic-order path has a different nonpositive rule.
  double result=1.;
  int negative=0;
  for(int j=span.begin;j<span.end;++j) {
    const double x=c[terms[j].index];
    if(simple) {
      negative+=x<0.;
      result*=x;
    } else {
      if(x<=0.) return 0.;
      result*=pow(x,terms[j].factor);
    }
  }
  return negative>1 ? 0. : result;
}

__device__ double arrhenius(Arrhenius a,double log_t,double inv_t) {
  return a.a*exp(a.b*log_t-a.theta_k*inv_t);
}

struct Constants {
  double high, low, log_fc, inverse;
};

__device__ Constants prepare(const Reaction &r,const Term *terms,double t,double log_t,
                             const double *potential) {
  Constants k{arrhenius(r.high,log_t,1./t),0.,0.,0.};
  if(r.kind==Kind::lindemann || r.kind==Kind::troe) k.low=arrhenius(r.low,log_t,1./t);
  if(r.kind==Kind::troe) {
    const double *a=r.troe;
    const double fc=(1.-a[0])*exp(-t*(1./a[1]))+a[0]*exp(-t*(1./a[2]))
                   +(a[3]==0. ? 0. : exp(-a[3]/t));
    k.log_fc=log10(fmax(fc,1.e-300));
  }
  if(r.reversible) k.inverse=fmin(exp(weighted_sum(r.net,terms,potential)),1.e300);
  return k;
}

__device__ double progress_rate(const Reaction &r,const Term *terms,Constants coeff,
                                const double *c,double total) {
  double k=coeff.high;
  if(r.kind!=Kind::plain) {
    const double bath=r.default_efficiency*total+weighted_sum(r.bath,terms,c);
    if(r.kind==Kind::third) k*=bath;
    else if(bath==0.) return 0.;
    else {
      const double pr=coeff.low*bath/(coeff.high+1.e-300);
      double broadening=1.;
      if(r.kind==Kind::troe) {
        const double f=coeff.log_fc;
        const double x=log10(fmax(pr,1.e-300))+(-.4-.67*f);
        const double z=x/(.75-1.27*f-.14*x);
        broadening=pow(10.,f/(1.+z*z));
      }
      k=(pr*(broadening/(1.+pr)))*coeff.high;
    }
  }
  const double forward=k*action(r.forward,r.simple_forward,terms,c);
  const double reverse=r.reversible ? k*coeff.inverse*action(r.reverse,r.simple_reverse,terms,c) : 0.;
  return forward-reverse;
}

struct Polynomial {
  double cp_r, h_rt, b, d, e, f;
};

__device__ Polynomial caloric(const double *a,double t,double t2,double t3,double t4) {
  const double b=a[1]*t,d=a[2]*t2,e=a[3]*t3,f=a[4]*t4;
  return {a[0]+b+d+e+f,a[0]+b/2.+d/3.+e/4.+f/5.+a[5]/t,b,d,e,f};
}

struct Point {
  double t, h, cp;
};

// Keep the mole-weighted accumulation in phase order. The PH port needs
// only these two scalars, not an Ns-by-reactor caloric workspace.
__device__ Point mixture(const Table &table,const double *y,double t) {
  double h=0., cp=0.;
  const double t2=t*t, t3=t2*t, t4=t2*t2;
  for(int i=0;i<table.shape.species;++i) {
    if(y[i]==0.) continue;
    const auto &s=table.species[i];
    const double amount=y[i]*(1./s.weight_kg_per_kmol);
    const auto value=caloric(t<=s.split_k ? s.low : s.high,t,t2,t3,t4);
    h+=amount*value.h_rt;
    cp+=amount*value.cp_r;
  }
  return {t,h*(table.shape.gas_constant*t),cp*table.shape.gas_constant};
}

__device__ bool valid_point(Point p) {
  return isfinite(p.h) && isfinite(p.cp) && p.cp>0.;
}

// Preserve the provider's representability exception near a zero of h.
// A jump at a NASA join is not an adjacent-temperature rounding bracket.
__device__ bool adjacent_root(const Table &table,const double *y,double target,
                              double gate,double lower,double upper,Point &state) {
  for(int i=0;i<8;++i) {
    const double r=target-state.h;
    const double t=nextafter(state.t,r>0. ? upper : lower);
    if(t==state.t) return false;
    const Point next=mixture(table,y,t);
    if(!valid_point(next)) return false;
    const double residual=target-next.h;
    if(fabs(residual)<=gate) {
      state=next;
      return true;
    }
    if((r<0.)!=(residual<0.)) {
      const double bound=8.*(fmax(state.cp,next.cp)*fabs(t-state.t));
      if(!isfinite(bound) || fabs(next.h-state.h)>bound) return false;
      if(fabs(residual)<fabs(r) || (fabs(residual)==fabs(r) && t<state.t)) state=next;
      state.h=target;
      return true;
    }
    state=next;
  }
  return false;
}

__device__ bool invert(const Table &table,const double *y,double target,double hint,
                       double lower,double upper,Point &state) {
  const double scale=fmax(1.,fabs(target)), gate=1.e-10*scale;
  double lo=lower, hi=upper;
  double t=isfinite(hint) && hint>=lo && hint<=hi ? hint : fmin(fmax(298.15,lo),hi);
  // Safeguard a cp-based Newton step by the unresolved temperature interval.
  // Check the actual enthalpy defect, never bracket width or temperature alone.
  for(int i=0;i<64;++i) {
    state=mixture(table,y,t);
    if(!valid_point(state)) return false;
    const double r=target-state.h;
    if(fabs(r)<=1.e-12*scale) return true;
    if(r>0.) lo=t;
    else hi=t;
    double next=t+r/state.cp;
    if(next<lo || next>hi) next=lo+.5*(hi-lo);
    if(next==t || nextafter(lo,hi)==hi) break;
    t=next;
  }
  return fabs(target-state.h)<=gate ||
         adjacent_root(table,y,target,gate,lower,upper,state);
}

__global__ void recover_states(Table table,Recovery b) {
  const auto row=blockIdx.x*blockDim.x+threadIdx.x;
  if(row>=static_cast<unsigned>(b.count)) return;
  const auto base=static_cast<std::size_t>(row)*table.shape.species;
  const double *y=b.mass_fraction+base;
  const double p=b.pressure_pa[row],target=b.target_j_kg[row];
  b.status[row]=1;
  if(!(p>0.) || !isfinite(p) || !isfinite(target)) return;
  double sum=0., inverse_weight=0.;
  for(int i=0;i<table.shape.species;++i) {
    if(!(y[i]>=0. && y[i]<=1.)) return;
    sum+=y[i];
    inverse_weight+=y[i]*(1./table.species[i].weight_kg_per_kmol);
  }
  if(fabs(sum-1.)>1.e-12*table.shape.species) return;
  b.status[row]=2;
  if(!(inverse_weight>0.) || !isfinite(inverse_weight)) return;
  const double hint=b.hint_k ? b.hint_k[row] : 0.;
  Point state{};
  b.status[row]=3;
  if(!invert(table,y,target,hint,b.minimum_k,b.maximum_k,state)) return;
  const double weight=1./inverse_weight;
  const double rho=p*weight/(table.shape.gas_constant*state.t);
  const double total=rho/weight;
  const double pressure=table.shape.gas_constant*total*state.t;
  b.status[row]=4;
  if(!(rho>0.) || !isfinite(rho) || !isfinite(pressure) ||
     fabs(pressure-p)>1.e-12*fmax(1.,p)) return;
  b.temperature_k[row]=state.t;
  b.density_kg_m3[row]=rho;
  b.enthalpy_j_kg[row]=state.h;
  b.cp_j_kg_k[row]=state.cp;
  if(b.total_kmol_m3) {
    b.total_kmol_m3[row]=total;
    for(int i=0;i<table.shape.species;++i) {
      b.concentration_kmol_m3[base+i]=rho*(y[i]*(1./table.species[i].weight_kg_per_kmol));
    }
  }
  b.status[row]=0;
}

// One cooperating block per state. No statically sized species buffers,
// inter-state atomics or cross-block dependencies. The species reduction
// preserves every signed contribution in the CPU channel order.
__global__ void evaluate_states(Table table,Batch batch) {
  const int row=blockIdx.x, lane=threadIdx.x, stride=blockDim.x;
  const double t=batch.temperature_k[row], total=batch.total_kmol_m3[row];
  if(!(t>0.) || !isfinite(t) || !isfinite(total)) {
    if(!lane) batch.status[row]=1;
    return;
  }
  const int ns=table.shape.species, nr=table.shape.reactions;
  const auto base=static_cast<std::size_t>(row)*ns;
  const double *c=batch.concentration_kmol_m3+base;
  double *potential=batch.potential+base;
  double *progress=batch.progress+static_cast<std::size_t>(row)*nr;
  const double gas_constant=table.shape.gas_constant, rt=gas_constant*t;
  const double log_t=log(t), log_c0=log(table.shape.reference_pa/rt);
  const double t2=t*t, t3=t2*t, t4=t2*t2;
  int error=0;
  for(int i=lane;i<ns;i+=stride) {
    const auto &s=table.species[i];
    const double *a=t<=s.split_k ? s.low : s.high;
    const auto v=caloric(a,t,t2,t3,t4);
    const double s_r=a[0]*log_t+v.b+v.d/2.+v.e/3.+v.f/4.+a[6];
    const double cp=gas_constant*v.cp_r/s.weight_kg_per_kmol;
    const double h=rt*v.h_rt/s.weight_kg_per_kmol;
    potential[i]=v.h_rt-s_r-log_c0;
    batch.cp_j_kg_k[base+i]=cp;
    batch.enthalpy_j_kg[base+i]=h;
    if(!isfinite(c[i])) error|=1;
    if(!isfinite(cp) || !isfinite(h) || !isfinite(potential[i])) error|=2;
  }
  const bool invalid=__syncthreads_or(error&1)!=0;
  const bool thermal=__syncthreads_or(error&2)!=0;
  if(invalid || thermal) {
    if(!lane) batch.status[row]=invalid+2*thermal;
    return;
  }
  for(int j=lane;j<nr;j+=stride) {
    const auto &r=table.reactions[j];
    const auto factors=prepare(r,table.terms,t,log_t,potential);
    progress[j]=progress_rate(r,table.terms,factors,c,total);
    if(!isfinite(progress[j])) error|=4;
  }
  __syncthreads();
  for(int i=lane;i<ns;i+=stride) {
    const double w=weighted_sum(table.groups[i],table.scatter,progress);
    batch.source_kmol_m3_s[base+i]=w;
    if(!isfinite(w)) error|=4;
  }
  const int failed=__syncthreads_or(error);
  if(!lane) batch.status[row]=failed ? 4 : 0;
}

#include "device_gas_bdf.cuh"

} // namespace

bool bind_table(Table &out,const void *host,std::size_t bytes,const void *device,
                const char *identity,std::size_t identity_bytes) noexcept {
  if(!host || bytes<sizeof(Header) || !device || !identity ||
     reinterpret_cast<std::uintptr_t>(device)%alignof(double)) return false;
  const auto *src=static_cast<const char *>(host);
  const auto *dst=static_cast<const char *>(device);
  const auto h=read_row<Header>(src,0);
  if(std::memcmp(h.format,"HFGAS001",8) || h.species<=0 || h.reactions<=0 ||
     h.terms<=0 || h.entries<=0 || !(h.gas_constant>0.) || !(h.reference_pa>0.) ||
     !std::isfinite(h.gas_constant) || !std::isfinite(h.reference_pa)) return false;
  const auto species=sizeof(Header);
  const auto reactions=species+sizeof(Species)*h.species;
  const auto terms=reactions+sizeof(Reaction)*h.reactions;
  const auto scatter=terms+sizeof(Term)*h.terms;
  const auto groups=scatter+sizeof(Term)*h.entries;
  const auto names=groups+sizeof(Span)*h.species;
  if(names>bytes || bytes-names!=identity_bytes || identity_bytes<65 ||
     std::memcmp(src+names,identity,identity_bytes)) return false;
  if(!valid_terms(src+terms,h.terms,h.species) ||
     !valid_terms(src+scatter,h.entries,h.reactions)) return false;
  for(int j=0;j<h.reactions;++j) {
    const auto r=read_row<Reaction>(src+reactions,j);
    if(r.kind<Kind::plain || r.kind>Kind::troe ||
       !valid_span(r.forward,h.terms) || !valid_span(r.reverse,h.terms) ||
       !valid_span(r.net,h.terms) || !valid_span(r.bath,h.terms)) return false;
  }
  int end=0;
  for(int i=0;i<h.species;++i) {
    const auto s=read_row<Species>(src+species,i);
    const auto range=read_row<Span>(src+groups,i);
    if(!(s.weight_kg_per_kmol>0.) || !(s.split_k>0.) || range.begin!=end ||
       !valid_span(range,h.entries)) return false;
    end=range.end;
  }
  if(end!=h.entries) return false;
  out={h,reinterpret_cast<const Species *>(dst+species),
       reinterpret_cast<const Reaction *>(dst+reactions),
       reinterpret_cast<const Term *>(dst+terms),reinterpret_cast<const Term *>(dst+scatter),
       reinterpret_cast<const Span *>(dst+groups)};
  return true;
}

bool evaluate(const Table &table,const Batch &b,void *stream) noexcept {
  if(!stream || !table.species || !table.reactions || !table.terms || !table.scatter ||
     !table.groups || b.count<=0 || !b.temperature_k || !b.total_kmol_m3 ||
     !b.concentration_kmol_m3 || !b.source_kmol_m3_s || !b.cp_j_kg_k ||
     !b.enthalpy_j_kg || !b.potential || !b.progress || !b.status) return false;
  const int threads=table.shape.reactions<=32 ? 32 : 128;
  evaluate_states<<<b.count,threads,0,static_cast<cudaStream_t>(stream)>>>(table,b);
  return cudaGetLastError()==cudaSuccess;
}

bool recover(const Table &table,const Recovery &b,void *stream) noexcept {
  if(!stream || !table.species || b.count<=0 || !(b.minimum_k>0.) ||
     !(b.maximum_k>b.minimum_k) || !std::isfinite(b.maximum_k) ||
     !b.pressure_pa || !b.target_j_kg || !b.mass_fraction || !b.temperature_k ||
     !b.density_kg_m3 || !b.enthalpy_j_kg || !b.cp_j_kg_k || !b.status ||
     (b.total_kmol_m3==nullptr)!=(b.concentration_kmol_m3==nullptr)) return false;
  recover_states<<<1+(b.count-1)/64,64,0,static_cast<cudaStream_t>(stream)>>>(table,b);
  return cudaGetLastError()==cudaSuccess;
}

std::size_t worker_size(const Table &table) noexcept {
  const std::size_t n=table.shape.species;
  return n*(2*n+kVectors)+5*std::size_t(table.shape.reactions);
}

bool advance(const Table &table,const Interval &b,double *work,
             std::size_t capacity,void *stream) noexcept {
  const auto width=worker_size(table);
  if(!table.reactions || !table.terms || !table.groups || !table.scatter ||
     !work || !width || capacity<width || !b.report || !b.duration_s || !b.mass_fraction ||
     b.mass_fraction==b.initial.mass_fraction || b.closure<0 || b.closure>=table.shape.species ||
     b.max_steps<=0 || !(b.atol_kmol_kg>0.) || !std::isfinite(b.atol_kmol_kg)) return false;
  if(!recover(table,b.initial,stream)) return false;
  const auto available=capacity/width;
  const int workers=available<std::size_t(b.initial.count) ? int(available) : b.initial.count;
  advance_intervals<<<workers,kWarpSize,0,static_cast<cudaStream_t>(stream)>>>(table,b,work,width);
  return cudaGetLastError()==cudaSuccess;
}

} // namespace hundun::detail::device::gas
