// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include <cuda_runtime.h>
#include "device_gas_detail.hpp"

#include <cmath>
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

__device__ double rate(const Reaction &r,const Term *terms,double t,double log_t,
                       const double *c,double total) {
  const double high=arrhenius(r.high,log_t,1./t);
  if(r.kind==Kind::plain) return high;
  const double bath=r.default_efficiency*total+weighted_sum(r.bath,terms,c);
  if(r.kind==Kind::third) return high*bath;
  if(bath==0.) return 0.;
  const double pr=arrhenius(r.low,log_t,1./t)*bath/(high+1.e-300);
  if(r.kind==Kind::lindemann) return (pr*(1./(1.+pr)))*high;
  const double *a=r.troe;
  const double fc=(1.-a[0])*exp(-t*(1./a[1]))+a[0]*exp(-t*(1./a[2]))
                 +(a[3]==0. ? 0. : exp(-a[3]/t));
  const double f=log10(fmax(fc,1.e-300));
  const double x=log10(fmax(pr,1.e-300))+(-.4-.67*f);
  const double z=x/(.75-1.27*f-.14*x);
  return (pr*(pow(10.,f/(1.+z*z))/(1.+pr)))*high;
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
    const double b=a[1]*t,d=a[2]*t2,e=a[3]*t3,f=a[4]*t4;
    const double h_rt=a[0]+b/2.+d/3.+e/4.+f/5.+a[5]/t;
    const double s_r=a[0]*log_t+b+d/2.+e/3.+f/4.+a[6];
    const double cp=gas_constant*(a[0]+b+d+e+f)/s.weight_kg_per_kmol;
    const double h=rt*h_rt/s.weight_kg_per_kmol;
    potential[i]=h_rt-s_r-log_c0;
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
    const double k=rate(r,table.terms,t,log_t,c,total);
    const double forward=k*action(r.forward,r.simple_forward,table.terms,c);
    double reverse=0.;
    if(r.reversible) {
      const double delta=weighted_sum(r.net,table.terms,potential);
      const double inv_kc=fmin(exp(delta),1.e300);
      reverse=k*inv_kc*action(r.reverse,r.simple_reverse,table.terms,c);
    }
    progress[j]=forward-reverse;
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

} // namespace hundun::detail::device::gas
