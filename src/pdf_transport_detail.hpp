// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "app_mode_detail.hpp"
#include "data_species_detail.hpp"
#include "device_run_detail.hpp"
#include "pdf_assembly_detail.hpp"
#include "pdf_schedule_detail.hpp"

#include <limits>
#include <type_traits>
#include <vector>

namespace hundun::detail {

struct PdfRowTrace {
  void begin(PdfEquation) const {}
  void face(int,int,float) const {}
  void row(int,int,float,const PdfRow&,const PdfRow&,const PdfRow&) const {}
  void end(PdfResult) const {}
  void solution(int,float) const {}
};

struct PdfPower {
  enum Term { normal, interpolation, inlet, outlet, immersed, spray,
              start, transported, density, equation, absolute, count };
  std::array<double,count> value{};
  const double* inventory{}; // physical carrier density at the step start [kg/m3]
};

// The structured IEM driver has a common patch type for all components.
// Only prescribed values depend on the scalar. A general callback cannot
// make this guarantee and retains independent row assembly and tracing.
struct PdfPatches {
  std::array<int,3> width;
  std::array<const int*,6> marker;
  std::array<const float*,6> data;
  int fields;
  const int* order{};
  int components{};
  const std::vector<std::array<int,2>>* outlets{};
  PdfPower* heat{}; // optional final auxiliary sweep audit

  PdfBoundary operator()(int d, int u, int v, int slot) const {
    const int i = u+1+(v+1)*width[d/2];
    const int mark = marker[d][i];
    if (mark!=-1) return {mark,0.f,true};
    if (order) {
      const int j=slot%components;
      slot+=order[j]-j;
    }
    return {mark,data[d][fields*i+6+slot],true};
  }
};

struct PdfCounts : PdfRowTrace {
  long long& solves;
  long long& iterations;
  std::vector<PdfResult>* results{};
  const int* order{};
  int components{};
  void end(PdfResult r, std::size_t component) const {
    if (results && order) {
      if (!component) results->resize(results->size()+components);
      (*results)[results->size()-components+order[component]]=r;
    } else if (results) results->push_back(r);
    ++solves;
    iterations += r.iterations;
  }
};

// The mesh has two layers for the limiter. The linear solver and the
// ordinary halo exchange use one. Preserve the second layer of every field.
struct PdfLayout {
  int nx, ny, nz;
  int cells() const { return (nx+4)*(ny+4)*(nz+4); }
  int compact() const { return (nx+2)*(ny+2)*(nz+2); }
  int cell(int i, int j, int k) const {
    return i+2+(nx+4)*(j+2+(ny+4)*(k+2));
  }
  template<class Visit>
  void each(int halo, Visit visit) const {
    for (int k=-halo; k<nz+halo; ++k)
      for (int j=-halo; j<ny+halo; ++j)
        for (int i=-halo; i<nx+halo; ++i) {
          const int pos[] = {i,j,k};
          const int q = i+1+(nx+2)*(j+1+(ny+2)*(k+1));
          visit(pos,cell(i,j,k),q);
        }
  }
};

// Use the face coefficient from the actual scalar row. The immersed
// gaseous supply is a prescribed mass source and has no diffusive link.
inline void inlet_power(const PdfGrid& grid,const PdfLayout& box,const PdfPatches& patch,
                        const std::array<std::vector<float>,3>& face,int slot,const float* h) {
  auto& power=patch.heat->value;
  for(int d=0;d<3;++d)for(int side=0;side<2;++side){
    const int u=(d+1)%3,v=(d+2)%3;
    const auto& a=grid.axis[d];
    int pos[3]{};
    pos[d]=side ? grid.size[d]-1 : 0;
    for(pos[v]=0;pos[v]<grid.size[v];++pos[v])
      for(pos[u]=0;pos[u]<grid.size[u];++pos[u]){
        const auto bc=pdf_patch(patch,2*d+side,pos,slot);
        if(bc.marker!=-1 && bc.marker!=-2)continue;
        const int p=box.cell(pos[0],pos[1],pos[2]);
        if(!grid.open(p))continue;
        const int s=grid.stride(d),left=side?p:p-s;
        const double delta=double(bc.value)-h[p];
        const double outward=(2*side-1)*double(a.flux[left+s]);
        if(bc.marker==-2) {
          power[PdfPower::outlet]-=outward*h[p];
          continue;
        }
        power[PdfPower::inlet]-=outward*bc.value;
        power[PdfPower::normal]+=double(a.metric[d][left]*face[d][left])*delta;
        power[PdfPower::interpolation]+=(side?a.weight[left]:1.-a.weight[left])*outward*delta;
      }
  }
}

// Audit the actual last auxiliary enthalpy solve before closure or reaction.
// The row operates on specific enthalpy. Transport the inventory with the
// very same signed mass rates before comparing it with a boundary power.
inline void transport_power(const PdfGrid& grid,const PdfLayout& box,const PdfPatches& patch,
                            const PdfTime& time,const PdfScalar& h,int slot,
                            const PdfRow* rows,const float* x) {
  using T=PdfPower;
  auto& power=patch.heat->value;
  const int sy=box.nx+2,sz=sy*(box.ny+2);
  box.each(0,[&](const int*,int p,int q) {
    if(!grid.open(p))return;
    const auto& r=rows[q];
    const double v=std::abs(grid.volume[p]),rho=patch.heat->inventory[p];
    const double current=x[q],past=h.history[p];
    double gain=0.;
    for(int d=0;d<3;++d) {
      const auto* flow=grid.axis[d].flux;
      gain+=double(flow[p])-flow[p+grid.stride(d)];
    }
    if(time.liquid) {
      gain-=time.liquid->mass[q];
      power[T::spray]-=time.liquid->heat[q];
    }
    if(grid.feed && grid.inlet && grid.inlet[p] && !grid.open(p-grid.stride(1))) {
      power[T::immersed]+=double(grid.supply[p])*grid.feed[patch.order?patch.order[slot]:slot];
    }
    power[T::start]+=rho*v*past;
    power[T::transported]+=(rho*v+time.dt*gain)*current;
    power[T::density]+=v*(rho-grid.density[p])*(current-past)/time.dt;
    // A*x-b, in W. Evaluate the stored FP32 coefficients in double
    // precision using the final owner value on both sides of MPI faces.
    const double residual=v*(double(r.center)*current-r.rhs
        -double(r.xm)*x[q-1]-double(r.xp)*x[q+1]
        -double(r.ym)*x[q-sy]-double(r.yp)*x[q+sy]
        -double(r.zm)*x[q-sz]-double(r.zp)*x[q+sz]);
    power[T::equation]+=residual;
    power[T::absolute]+=std::abs(residual);
  });
}

// COAST compressible IEM stage. The caller owns the step-start history,
// geometry, stochastic forcing and controls. The field-major scalar array
// starts with one auxiliary field, followed by the physical fields.
// Pass trial storage. Discard it on failure. The caller validates lengths,
// non-aliasing and collective agreement on the layout and controls before
// entry. Domain exchanges operate on compact, x-fast, single-halo buffers.
template<class Boundary, class Comm, class Trace = PdfRowTrace>
bool advance_pdf(SolverMode mode, const PdfGrid& grid, const PdfTime& time,
                 int fields, int species, std::vector<PdfScalar>& scalars,
                 Boundary patch, Comm& comm, Trace trace = {}) {
  if (mode != SolverMode::coast || fields < 2 || species < 1 ||
      (std::size_t(fields)+1)*(std::size_t(species)+1) != scalars.size() ||
      !(time.dt > 0) || !std::isfinite(time.dt) || !time.mixing.supported()) return false;
  const auto& n = grid.size;
  const auto limit = std::numeric_limits<int>::max();
  if (n[0] < 1 || n[1] < 1 || n[2] < 1 || scalars.size() > std::size_t(limit) ||
      std::size_t(n[0])+4 > std::size_t(limit)/(std::size_t(n[1])+4)/(std::size_t(n[2])+4))
    return false;
  const PdfLayout box{n[0],n[1],n[2]};
  const int components = species+1;
  constexpr bool shared = std::is_same_v<Boundary,PdfPatches> && std::is_same_v<Trace,PdfCounts>;
  if (bool(time.cd)!=bool(time.root) || (time.cd && (!shared || time.split))) return false;
  int heat=species;
  if constexpr (std::is_same_v<Boundary,PdfPatches>) {
    if (patch.fields<6 || std::size_t(patch.fields-6)<scalars.size() ||
        !pdf_order(patch.order,patch.components,components)) return false;
    if (patch.order)
      heat=int(std::find(patch.order,patch.order+components,species)-patch.order);
  }
  if constexpr (std::is_same_v<Trace,PdfCounts>) {
    if (!pdf_order(trace.order,trace.components,components)) return false;
    if constexpr (shared) {
      if (bool(trace.order)!=bool(patch.order) ||
          (trace.order && !std::equal(trace.order,trace.order+components,patch.order))) return false;
    }
  }
  // This is the assembly tile size, not a bound on the number of species.
  // Reuse the same buffers for successive tiles and solve the tail singly.
  constexpr int tile = 8;
  if(time.device && (!shared || components!=tile || time.cd || time.liquid))return false;
  static_assert(tile==device::width);
  const int grouped = shared ? components-components%tile : 0;
  PdfWorkspace workspace;
  std::array<std::vector<float>,tile-1> sources;
  if (grouped) for (auto& b : sources) b.resize(box.compact());
  std::vector<float> gamma(box.cells()), x(std::size_t(box.compact())*(time.device ? tile : 1));
  std::array<std::vector<float>,3> face;
  for (auto& a : face) a.resize(box.cells());
  std::vector<PdfRow> rows(box.compact());
  std::vector<float> rates(box.nx);
  auto exchange = [&](float* a) {
    box.each(1,[&](const int*,int p,int q) { x[q] = a[p]; });
    comm.exchange(x.data());
    box.each(1,[&](const int*,int p,int q) { a[p] = x[q]; });
  };

  auto diffusivity = [&]() {
    for (int p=0; p<box.cells(); ++p)
      gamma[p] = grid.turbulent[p]/.70f+grid.molecular[p]/.70f;
    if constexpr (shared) {
      float* values[] = {gamma.data()};
      comm.exchange(values,1,2,1);
    } else exchange(gamma.data());
  };
  // The two-halo coefficient field is immutable during all PDF solves.
  // TVD reads the unmasked physical ghosts. Cross diffusion reads the
  // masked copy prepared after the first three face calculations.
  std::vector<float> unmasked;
  if constexpr (shared) {
    diffusivity();
    unmasked=gamma;
  }
  auto sweep = [&](int base, bool first) {
    if constexpr (!shared) diffusivity();
    const float* diffus = shared ? unmasked.data() : gamma.data();
    for (int d=0; d<3; ++d) {
      const int s = grid.stride(d);
      const auto& a = grid.axis[d];
      auto& g = face[d];
      std::fill(g.begin(),g.end(),0.f);
      box.each(0,[&](const int* pos,int p,int) {
        const auto build = [&](int i,int j) {
          const bool low = j == -1 && pdf_patch(patch,2*d,pos,base).marker != -100;
          const bool high = j == n[d]-1 && pdf_patch(patch,2*d+1,pos,base).marker != -100;
          const PdfFace f{a.weight[i],a.flux[i+s],a.metric[d][i],grid.volume[i],
                          low ? 0.f : grid.distance(i-s,s),grid.distance(i,s),
                          high ? 0.f : grid.distance(i+s,s),diffus[i],diffus[i+s],
                          grid.open(i),grid.open(i+s),grid.open(i+2*s)};
          g[i] = kTvd.face(f,components,time.small,time.epsilon,[&](int c,int offset) {
            return scalars[base+c].value[i+offset*s];
          });
        };
        if (pos[d] == 0) build(p-s,-1);
        build(p,pos[d]);
      });
      if constexpr (!shared) {
        exchange(g.data());
        box.each(0,[&](const int* pos,int p,int) {
          if (pos[d] == 0) trace.face(d,p-s,g[p-s]);
          trace.face(d,p,g[p]);
        });
      }
    }
    if constexpr (shared) {
      float* planes[] = {face[0].data(),face[1].data(),face[2].data()};
      comm.exchange(planes,3,2,1);
      if (!first) return;
    }
    // Physical ghost diffusivity is cleared only after the three TVD passes.
    box.each(0,[&](const int* pos,int p,int) {
      for (int d=0; d<3; ++d) {
        if (pos[d] == 0 && pdf_patch(patch,2*d,pos,base).marker != -100)
          gamma[p-grid.stride(d)] = 0.f;
        if (pos[d] == n[d]-1 && pdf_patch(patch,2*d+1,pos,base).marker != -100)
          gamma[p+grid.stride(d)] = 0.f;
      }
    });
  };

  // Assemble the tile's sources before writing its first solution.
  // Each one reads only its own scalar, history, prescribed value, noise
  // and (for the physical fields) the finished auxiliary field.
  auto assemble = [&](PdfEquation e,int slot,auto lanes) {
    constexpr int width=decltype(lanes)::value;
    const int h=heat-int(e.component);
    std::array<const float*,width> values;
    for (int j=0; j<width; ++j) values[j]=scalars[slot+j].value;
    int index=0;
    box.each(0,[&](const int* pos,int p,int q) {
      std::array<float,width> rhs{};
      const PdfRow spatial = pdf_spatial(grid,gamma.data(),
          {face[0].data(),face[1].data(),face[2].data()},values,p,rhs);
      // As on external feed patches, do not add a stochastic source
      // on the injection face. The old prescribed row also excluded it.
      const bool injector=grid.inlet && grid.inlet[p];
      if (e.field && !injector)
        for (int j=0; j<width; ++j) rhs[j]+=scalars[slot+j].noise[p];
      if (h>=0 && h<width) rhs[h]=grid.work(p,rhs[h]);
      auto a=spatial;
      if (const auto* liquid=time.liquid) {
        // All five fields see identical dilution. Fuel and heat are
        // the same signed transfers for every realization.
        const float volume=std::abs(grid.volume[p]);
        const float mass=liquid->mass[q];
        a.center-=mass/volume;
        const int vapor=liquid->vapor-int(e.component);
        if (vapor>=0 && vapor<width) rhs[vapor]-=mass/(liquid->weight*volume);
        if (h>=0 && h<width)
          rhs[h]-=liquid->heat[q]/volume;
      }
      a.rhs=rhs[0];
      std::array<PdfBoundary,6> bc{};
      for (int d=0; d<3; ++d) {
        if (pos[d] == 0) bc[2*d] = pdf_patch(patch,2*d,pos,slot);
        if (pos[d] == n[d]-1) bc[2*d+1] = pdf_patch(patch,2*d+1,pos,slot);
        bc[2*d].fluid = grid.open(p-grid.stride(d));
        bc[2*d+1].fluid = grid.open(p+grid.stride(d));
      }
      const auto inlet = [&](int face,float link) {
        for (int j=1; j<width; ++j) {
          const float value=pdf_patch(patch,face,pos,slot+j).value;
          if (!std::isfinite(value)) return false;
          rhs[j]+=link*value;
        }
        return true;
      };
      // A nonfinite diagonal propagates through the first global check.
      if (!pdf_boundary(a,grid.open(p),bc,inlet))
        a.center=std::numeric_limits<float>::quiet_NaN();
      else if (!grid.open(p)) rhs.fill(0.f);
      else if (injector) {
        if (grid.feed) {
          // Keep both ends of every interior flux. On the blocked lower
          // face only, add the incoming mass times (feed - local value).
          const float feed=grid.feed_rate(p);
          const auto feed_slot=[&](int k){
            if constexpr (shared) if (patch.order) return patch.order[k];
            return k;
          };
          a.center+=feed;
          for (int j=0;j<width;++j) {
            const int k=int(e.component)+j;
            const float value=grid.feed[feed_slot(k)];
            if (!j) a.rhs+=feed*value;
            else rhs[j]+=feed*value;
          }
        } else {
          a={};
          rhs.fill(0.f);
        }
      }
      rows[q]=a;
      if (!time.split && e.field && !time.cd && pos[0]==0)
        time.mixing.rates(box.nx,grid.volume+p,grid.molecular+p,grid.turbulent+p,rates.data());
      for (int j=0; j<width; ++j) {
        const auto* target=!time.split && e.field ? scalars[e.component+j].value : nullptr;
        auto row=a;
        if (j) row.rhs=rhs[j];
        float beta=rates[pos[0]];
        if constexpr (shared) if (time.cd && target) {
          const int z=int(e.component)+j;
          const int index=p*components+(patch.order ? patch.order[z] : z);
          const float m=(grid.turbulent[p]+grid.molecular[p])/std::pow(std::abs(grid.volume[p]),2.f/3.f);
          beta=.5f*m*time.cd[index]*std::pow(time.root[index],1.f/3.f);
        }
        pdf_time(row,grid,time,p,scalars[slot+j].history[p],beta,target);
        if (!j) rows[q]=row;
        else sources[j-1][q]=row.rhs;
      }
      trace.row(index++,p,x[q],spatial,a,rows[q]);
    });
  };

  std::vector<float*> overlap;
  if constexpr (shared) if (time.liquid || time.current_overlap) overlap.resize(components);
  return advance_pdf(fields,species,[&](PdfEquation e) {
    e.heat=int(e.component)==heat;
    const int base = int(e.field)*components;
    const int slot = base+int(e.component);
    const auto& scalar = scalars[slot];
    if(time.device && e.component)return true; // committed with the first lane
    trace.begin(e);
    if (e.component == 0) {
      workspace.reset();
      // The owner of a partition face needs two neighbours for TVD. On
      // sweep two they must include the first solution on the other rank.
      // Field zero also starts from moments reset over just one halo.
      if constexpr (shared) {
        if (time.liquid || (time.current_overlap && (!e.field || e.sweep))) {
          for (int j=0;j<components;++j) overlap[j]=scalars[base+j].value;
          // Backflow can use the exterior value as the upstream sample
          // on the last interior TVD face. Extend the current iterate
          // before exchanging halos. The time source remains unchanged.
          if(e.sweep && patch.outlets)
            for(auto* x0:overlap)
              for(auto [owner,ghost]:*patch.outlets)x0[ghost]=x0[owner];
          comm.exchange(overlap.data(),components,2,2);
        }
      }
      sweep(base,e.field==0 && e.sweep==0);
    }
    if constexpr(shared) {
      if(time.device) {
        // In this layout the first lane already assembles every RHS before
        // writing any scalar. The next TVD sweep still waits for all lanes.
        assemble(e,slot,std::integral_constant<int,tile>{});
        device::Batch batch{};
        batch.count=tile;
        batch.small=time.small;
        batch.allow_best=e.field==0;
        const int stride=box.compact();
        const float* right[tile-1];
        PdfResult result[tile]{};
        for(int j=0;j<tile;++j) {
          const auto& s=scalars[slot+j];
          batch.control[j]={s.scale,s.tolerance,s.limit};
          if(j)right[j-1]=sources[j-1].data();
          box.each(1,[&](const int*,int p,int q){x[j*stride+q]=s.value[p];});
        }
        if(!time.device->transport(batch,rows.data(),right,x.data(),result))return false;
        for(int j=0;j<tile;++j) {
          trace.end(result[j],j);
          auto* dst=scalars[slot+j].value;
          box.each(0,[&](const int*,int p,int q){dst[p]=x[j*stride+q];});
        }
        return true;
      }
    }
    // Only the working iterate is exchanged. The time source stays fixed.
    box.each(1,[&](const int*,int p,int q) { x[q] = scalar.value[p]; });
    if (time.cd && e.field) {
      // The physical component changes the diagonal as well as the RHS.
      // Keep the packed halo sweep, but never reuse another species' DILU.
      workspace.reset();
      assemble(e,slot,std::integral_constant<int,1>{});
    } else if (e.component<std::size_t(grouped)) {
      if (const auto lane=e.component%tile) {
        const auto& b=sources[lane-1];
        box.each(0,[&](const int*,int,int q) { rows[q].rhs=b[q]; });
      } else assemble(e,slot,std::integral_constant<int,tile>{});
    } else assemble(e,slot,std::integral_constant<int,1>{});
    const auto result = kBicgstab.solve(rows.data(),x.data(),box.nx,box.ny,box.nz,
        scalar.scale,scalar.tolerance,scalar.limit,time.small,comm,e.field == 0,
        shared ? &workspace : nullptr);
    if constexpr (std::is_same_v<Trace,PdfCounts>) trace.end(result,e.component);
    else trace.end(result);
    if (!result.valid) return false;
    // Updating the current sweep never changes the step-start history.
    int index = 0;
    box.each(0,[&](const int*,int p,int q) {
      scalar.value[p] = x[q];
      trace.solution(index++,x[q]);
    });
    if constexpr(shared) {
      if(patch.heat && e.field==0 && e.sweep==1 && e.heat) {
        inlet_power(grid,box,patch,face,slot,scalar.value);
        // x is the completed scalar's compact scratch, no longer live.
        comm.exchange(x.data());
        transport_power(grid,box,patch,time,scalar,slot,rows.data(),x.data());
      }
    }
    return true;
  });
}

// Storage is always in phase order. Only the lightweight solve descriptors
// change order, including for a closure species transported by COAST.
struct PdfColumns {
  float* value;
  const float *history, *noise, *scale, *tolerance;
  const int *limit, *scheme;
  int cells;
};

template<class Comm>
bool transport_fields(const PdfPlan& plan,const PdfGrid& grid,const PdfTime& time,
                      const PdfColumns& data,PdfPatches patch,Comm& comm,
                      long long& solves,long long& iterations,
                      std::vector<PdfResult>* results=nullptr) {
  std::vector<PdfScalar> state;
  state.reserve(plan.scalars);
  for (int i=0;i<plan.scalars;++i) {
    const int j=plan.slot(i);
    const auto offset=std::size_t(j)*data.cells;
    if (!kTvd.selected(data.scheme[j]) || data.limit[j]<=0) return false;
    state.push_back({data.value+offset,data.history+offset,data.noise+offset,
                     data.scale[j],data.tolerance[j],unsigned(data.limit[j])});
  }
  patch.order=plan.mapping();
  patch.components=plan.components;
  return advance_pdf(SolverMode::coast,grid,time,plan.fields,plan.species,state,patch,comm,
      PdfCounts{{},solves,iterations,results,patch.order,patch.components});
}

}  // namespace hundun::detail
