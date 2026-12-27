// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

// Included after the ideal-gas table operators in device_gas.cu. One warp
// owns an interval. The dimension, closure and kinetics come from the phase.
// Fixed-leading-coefficient BDF (orders 1..5), dense modified Newton, scalar
// absolute tolerance in kmol/kg. No shared step or error norm across rows.
constexpr unsigned kMask=0xffffffffu;
constexpr int kWarpSize=32;
constexpr int kVectors=14;

struct Reactor {
  const Table &table;
  double *history,*correction,*trial,*source,*perturbed,*update,*concentration,*pivot,*saved;
  double *jacobian,*matrix,*progress,*cache;
  int n,nr,lane;
  double density,epsilon;
  Report stats{};
  int order=1, delay=2, last_factor=-1, last_jacobian=-1;
  double step=0., previous[6]{}, polynomial[6]{}, inverse=1.;
  double gamma_saved=0., convergence=1., error_scale=0.;
  double up_scale=0., down_scale=0., order_scale=0., saved_scale=0.;

  __device__ Reactor(const Table &a,double *data,double rho,double atol)
    : table(a),n(a.shape.species),nr(a.shape.reactions),lane(threadIdx.x),
      density(rho),epsilon(atol) {
    history=data;
    correction=data+6*n;
    trial=correction+n;
    source=trial+n;
    perturbed=source+n;
    update=perturbed+n;
    concentration=update+n;
    pivot=concentration+n;
    saved=pivot+n;
    jacobian=data+kVectors*n;
    matrix=jacobian+n*n;
    progress=matrix+n*n;
    cache=progress+nr;
  }

  __device__ double *z(int j) const { return history+n*j; }

  __device__ bool initialize(double t,const double *y) {
    // saved is spare until order adaptation starts.
    const double log_t=log(t), log_c0=log(table.shape.reference_pa/(table.shape.gas_constant*t));
    const double t2=t*t,t3=t2*t,t4=t2*t2;
    for(int j=lane;j<n;j+=kWarpSize) {
      const auto &s=table.species[j];
      const double *a=t<=s.split_k ? s.low : s.high;
      const auto v=caloric(a,t,t2,t3,t4);
      const double entropy=a[0]*log_t+v.b+v.d/2.+v.e/3.+v.f/4.+a[6];
      saved[j]=v.h_rt-entropy-log_c0;
      history[j]=y[j]/s.weight_kg_per_kmol;
    }
    __syncwarp();
    int bad=0;
    for(int j=lane;j<nr;j+=kWarpSize) {
      const auto k=prepare(table.reactions[j],table.terms,t,log_t,saved);
      cache[j]=k.high;
      cache[nr+j]=k.low;
      cache[2*nr+j]=k.log_fc;
      cache[3*nr+j]=k.inverse;
      if(!isfinite(k.high) || !isfinite(k.low) || !isfinite(k.log_fc) || !isfinite(k.inverse)) bad=1;
    }
    __syncwarp();
    return !__any_sync(kMask,bad);
  }

  __device__ bool derivative(const double *x,double *out,int column=-1,double bump=0.) {
    ++stats.evaluations;
    // MolarReactor forms Y from z before conversion back to specific moles.
    // The total concentration changes even at fixed temperature and density.
    __syncwarp();
    double total=0.;
    if(!lane) {
      double sum=0.;
      for(int i=0;i<n;++i) {
        const double w=table.species[i].weight_kg_per_kmol;
        const double u=((i==column ? x[i]+bump : x[i])*w)*(1./w);
        sum+=u;
        concentration[i]=u*density;
      }
      total=density/(1./sum);
    }
    total=__shfl_sync(kMask,total,0);
    __syncwarp();
    for(int j=lane;j<nr;j+=kWarpSize) {
      const Constants k{cache[j],cache[nr+j],cache[2*nr+j],cache[3*nr+j]};
      progress[j]=progress_rate(table.reactions[j],table.terms,k,concentration,total);
    }
    __syncwarp();
    int bad=0;
    for(int i=lane;i<n;i+=kWarpSize) {
      out[i]=weighted_sum(table.groups[i],table.scatter,progress)/density;
      if(!isfinite(out[i])) bad=1;
    }
    __syncwarp();
    return !__any_sync(kMask,bad);
  }

  __device__ double norm(const double *v) const {
    __syncwarp();
    double sum=0.;
    if(!lane) {
      for(int j=0;j<n;++j) {
        const double value=v[j]*(1./epsilon);
        sum+=value*value;
      }
    }
    return sqrt(__shfl_sync(kMask,sum,0)/n);
  }

  __device__ bool first_step(double duration) {
    const double lower=100.*(DBL_EPSILON*duration);
    double upper=.1*duration;
    if(!lane) {
      double bound=0.;
      for(int i=0;i<n;++i)
        bound=fmax(bound,fabs(z(1)[i])/(.1*fabs(history[i])+epsilon));
      if(bound*upper>1.) upper=1./bound;
    }
    upper=__shfl_sync(kMask,upper,0);
    double guess=sqrt(lower*upper);
    if(upper>=lower) {
      for(int k=0;k<4;++k) {
        for(int j=lane;j<n;j+=kWarpSize) trial[j]=history[j]+guess*z(1)[j];
        if(!derivative(trial,source)) return false;
        for(int j=lane;j<n;j+=kWarpSize) update[j]=(source[j]-z(1)[j])*(1./guess);
        const double d=norm(update);
        const double next=d*upper*upper>2. ? sqrt(2./d) : sqrt(guess*upper);
        if(k>0 && next>2.*guess) break;
        const double ratio=next/guess;
        guess=next;
        if(ratio>.5 && ratio<2.) break;
      }
      guess=fmin(upper,fmax(lower,.5*guess));
    }
    previous[0]=step=guess;
    for(int i=lane;i<n;i+=kWarpSize) z(1)[i]*=step;
    return step>0. && isfinite(step);
  }

  // Same componentwise finite-difference scale as a scalar-tolerance dense
  // CVODE system. Only one perturbed column is live at a time.
  __device__ bool differentiate() {
    ++stats.jacobians;
    last_jacobian=stats.steps;
    const double size=norm(source);
    const double floor=size!=0. ? 1000.*step*DBL_EPSILON*n*size : 1.;
    for(int j=0;j<n;++j) {
      const double dx=fmax(sqrt(DBL_EPSILON)*fabs(history[j]),floor*epsilon);
      if(!derivative(history,perturbed,j,dx)) return false;
      for(int i=lane;i<n;i+=kWarpSize)
        jacobian[j*n+i]=(perturbed[i]-source[i])*(1./dx);
    }
    __syncwarp();
    return true;
  }

  // Column-major dense LU. Store pivots and multipliers with this worker.
  __device__ bool factor(double gamma) {
    for(int i=lane;i<n*n;i+=kWarpSize) matrix[i]=-gamma*jacobian[i];
    __syncwarp();
    for(int j=lane;j<n;j+=kWarpSize) matrix[j*n+j]+=1.;
    for(int k=0;k<n;++k) {
      __syncwarp();
      double *column=matrix+k*n;
      int p=k;
      if(!lane) {
        for(int i=k+1;i<n;++i)
          if(fabs(column[i])>fabs(column[p])) p=i;
        pivot[k]=p;
        const double tmp=column[k];column[k]=column[p];column[p]=tmp;
      }
      p=__shfl_sync(kMask,p,0);
      __syncwarp();
      if(column[k]==0. || !isfinite(column[k])) return false;
      for(int i=k+1+lane;i<n;i+=kWarpSize) column[i]*=1./column[k];
      __syncwarp();
      for(int j=k+1+lane;j<n;j+=kWarpSize) {
        double *x=matrix+j*n;
        const double top=x[p];x[p]=x[k];x[k]=top;
        if(top!=0.) for(int i=k+1;i<n;++i) x[i]-=top*column[i];
      }
    }
    last_factor=stats.steps;
    gamma_saved=gamma;
    convergence=1.;
    return true;
  }

  __device__ void solve(double gamma) {
    for(int k=0;k<n;++k) {
      __syncwarp();
      if(!lane) {
        const int p=int(pivot[k]);
        const double tmp=update[k];update[k]=update[p];update[p]=tmp;
      }
      __syncwarp();
      for(int i=k+1+lane;i<n;i+=kWarpSize) update[i]-=update[k]*matrix[k*n+i];
    }
    for(int k=n-1;k>=0;--k) {
      __syncwarp();
      if(!lane) update[k]/=matrix[k*n+k];
      __syncwarp();
      for(int i=lane;i<k;i+=kWarpSize) update[i]-=update[k]*matrix[k*n+i];
    }
    __syncwarp();
    if(gamma!=gamma_saved) {
      const double gain=2./(1.+gamma/gamma_saved);
      for(int i=lane;i<n;i+=kWarpSize) update[i]*=gain;
    }
  }

  __device__ bool correct(int retry,double &error) {
    const double gamma=step*inverse;
    bool rebuild=!stats.steps || retry || stats.steps>=last_factor+20 ||
                 fabs(gamma/gamma_saved-1.)>.3;
    bool fresh=!stats.steps || retry==1 || stats.steps>last_jacobian+50;
    for(int pass=0;pass<2;++pass) {
      for(int i=lane;i<n;i+=kWarpSize) correction[i]=0.;
      if(!derivative(history,source)) return false;
      if(rebuild) {
        if(fresh && !differentiate()) return false;
        if(!factor(gamma)) return false;
      }
      double last=0.;
      for(int j=0;j<3;++j) {
        for(int i=lane;i<n;i+=kWarpSize)
          update[i]=gamma*source[i]-(inverse*z(1)[i]+correction[i]);
        solve(gamma);
        const double size=norm(update);
        if(!isfinite(size)) return false;
        for(int i=lane;i<n;i+=kWarpSize) {
          correction[i]+=update[i];
          trial[i]=history[i]+correction[i];
        }
        if(j) convergence=fmax(.3*convergence,size/last);
        if(size*fmin(1.,convergence)<=.1/error_scale) {
          error=error_scale*(j ? norm(correction) : size);
          return isfinite(error);
        }
        if(j==2 || (j && size>2.*last)) break;
        last=size;
        if(!derivative(trial,source)) return false;
      }
      if(rebuild && fresh) return false;
      fresh=rebuild=true;
    }
    return false;
  }

  // Nordsieck correction polynomial. The most distant root enforces a
  // fixed leading coefficient even when the preceding steps differ.
  __device__ void coefficients() {
    for(int j=0;j<=5;++j) polynomial[j]=j<2 ? 1. : 0.;
    double alpha=-1.,mesh=-1.,span=step,actual=1.,shift=1.;
    for(int j=2;j<=order;++j) {
      span+=previous[j-2];
      actual=step/span;
      alpha-=1./j;
      shift=actual;
      if(j==order) {
        shift=-polynomial[1]-alpha;
        mesh=-polynomial[1]-actual;
      }
      for(int k=j;k>0;--k) polynomial[k]+=polynomial[k-1]*shift;
    }
    inverse=1./polynomial[1];
    const double a=1.-mesh+alpha,b=1.+order*a;
    error_scale=fabs(a/(alpha*b));
    order_scale=fabs(b*shift/(polynomial[order]*actual));
    if(delay!=1) return;
    if(order>1) {
      const double v=alpha+1./order;
      down_scale=fabs((1.-(mesh+actual)+v)*shift/(v*polynomial[order]));
    }
    if(order<5) {
      const double r=step/(span+previous[order-1]),v=alpha-1./(order+1);
      up_scale=fabs((1.-(mesh-r)+v)/(b*r*(order+2)*v));
    }
  }

  __device__ void resize(double factor) {
    double power=1.;
    for(int k=1;k<=order;++k) {
      power*=factor;
      for(int i=lane;i<n;i+=kWarpSize) z(k)[i]*=power;
    }
    step*=factor;
  }

  __device__ void change_order(int next) {
    if(order==next) return;
    const bool raise=next>order;
    const int degree=raise ? order : order-1;
    double span=raise ? step : 0.,last=1.,alpha=-1.,sum=1.,product=1.;
    double weight[6]={0.,0.,1.};
    for(int j=2;j<=degree;++j) {
      span+=previous[raise ? j-1 : j-2];
      const double r=span/step;
      for(int k=j;k>=2;--k) weight[k]=weight[k]*(raise ? last : r)+weight[k-1];
      if(raise) {
        last=r;
        product*=r;
        alpha-=1./j;
        sum+=1./r;
      }
    }
    for(int i=lane;i<n;i+=kWarpSize) {
      if(raise) z(next)[i]=((-alpha-sum)/product)*saved[i];
      for(int j=2;j<=degree;++j) z(j)[i]+=(raise ? weight[j] : -weight[j])*z(degree+1)[i];
    }
    order=next;
    delay=order+1;
  }

  __device__ void predict(double sign) {
    for(int i=lane;i<n;i+=kWarpSize)
      for(int j=order-1;j>=0;--j)
        for(int k=j;k<order;++k) z(k)[i]+=sign*z(k+1)[i];
  }

  __device__ static double growth(double estimate,int power) {
    return 1./(pow(estimate,1./power)+1.e-6);
  }

  __device__ void adapt(double error,bool retry) {
    --delay;
    if(order<5 && delay==1) {
      for(int i=lane;i<n;i+=kWarpSize) saved[i]=correction[i];
      saved_scale=order_scale;
    }
    if(retry) {
      if(delay<2) delay=2;
      return;
    }
    double eta=growth(6.*error,order+1);
    int next=order;
    if(!delay) {
      delay=2;
      const double down=order>1 ? growth(6.*(down_scale*norm(z(order))),order) : 0.;
      double up=0.;
      if(order<5) {
        double power=1.;
        for(int j=0;j<=order;++j) power*=step/previous[1];
        const double ratio=(order_scale/saved_scale)*power;
        for(int i=lane;i<n;i+=kWarpSize) update[i]=correction[i]-ratio*saved[i];
        up=growth(10.*(up_scale*norm(update)),order+2);
      }
      if(up>eta && up>down) {
        eta=up;next=order+1;
        for(int i=lane;i<n;i+=kWarpSize) saved[i]=correction[i];
      } else if(down>eta) {
        eta=down;next=order-1;
      }
    }
    if(eta>=1.5) {
      change_order(next);
      resize(fmin(eta,stats.steps==1 ? 1.e4 : 10.));
    }
  }

  __device__ int integrate(double duration,int limit,double *initial_rate) {
    if(!derivative(history,z(1))) return -2;
    if(initial_rate) for(int i=lane;i<n;i+=kWarpSize) initial_rate[i]=z(1)[i];
    if(!first_step(duration)) return -2;
    double elapsed=0.;
    while(stats.steps<limit) {
      int errors=0,failures=0,retry=0;
      double error=0.;
      if(!(DBL_EPSILON*norm(history)<=1.)) return -3;
      for(;;) {
        if(!(step>0.) || !isfinite(step) || elapsed+step==elapsed) return -4;
        predict(1.);
        coefficients();
        if(!correct(retry,error)) {
          predict(-1.);
          ++stats.convergence_failures;
          if(++failures>=10) return -5;
          retry=1;
          resize(.25);
          continue;
        }
        if(error<=1.) break;
        predict(-1.);
        ++stats.error_tests;
        if(++errors>=7) return -4;
        retry=2;
        if(errors<=3) {
          const double ratio=fmax(.1,growth(6.*error,order+1));
          resize(errors==1 ? ratio : fmin(.2,ratio));
        } else if(order>1) {
          change_order(order-1);
          resize(.1);
        } else {
          step*=.1;
          previous[0]=step;
          if(!derivative(history,z(1))) return -2;
          for(int i=lane;i<n;i+=kWarpSize) z(1)[i]*=step;
          delay=10;
        }
      }
      ++stats.steps;
      stats.order=order;
      stats.max_error=fmax(stats.max_error,error);
      elapsed+=step;
      for(int j=order;j>0;--j) previous[j]=previous[j-1];
      previous[0]=step;
      for(int i=lane;i<n;i+=kWarpSize)
        for(int j=0;j<=order;++j) z(j)[i]+=polynomial[j]*correction[i];
      if(elapsed>=duration) {
        const double s=(duration-elapsed)/step;
        for(int i=lane;i<n;i+=kWarpSize) {
          double value=z(order)[i];
          for(int j=order-1;j>=0;--j) value=z(j)[i]+s*value;
          trial[i]=value;
        }
        __syncwarp();
        return 0;
      }
      adapt(error,retry!=0);
    }
    return -1;
  }

  // One ordered reduction after the interval. Compensate the sum of the
  // independent fractions before assigning the configured closure slot.
  __device__ int close(const Interval &b,int row,const double *initial,double *final) {
    double sum=0., compensation=0.;
    for(int i=0;i<n;++i) {
      if(!isfinite(trial[i])) return -6;
      if(i==b.closure) continue;
      stats.repair_kmol_kg+=fmax(-trial[i],0.);
      final[i]=fmax(0.,trial[i]*table.species[i].weight_kg_per_kmol);
      const double next=sum+final[i];
      compensation+=sum>=final[i] ? (sum-next)+final[i] : (final[i]-next)+sum;
      sum=next;
    }
    final[b.closure]=(1.-sum)-compensation;
    constexpr double ref=298.15,t2=ref*ref,t3=t2*ref,t4=t2*t2;
    double scale=0.;
    sum=0.;
    for(int j=0;j<n;++j) {
      if(!(final[j]>=0. && final[j]<=1.)) return -6;
      sum+=final[j];
      const auto &s=table.species[j];
      const double h=caloric(ref<=s.split_k ? s.low : s.high,ref,t2,t3,t4).h_rt;
      const double hf=(table.shape.gas_constant*ref)*h/s.weight_kg_per_kmol;
      const double delta=density*(final[j]-initial[j]);
      stats.mass_defect_kg_m3+=delta;
      stats.heat_j_m3-=hf*delta;
      scale+=fabs(delta);
    }
    if(fabs(sum-1.)>2.e-12 || !isfinite(stats.heat_j_m3) ||
       fabs(stats.mass_defect_kg_m3)>1.e-12+1.e-9*scale) return -6;
    const auto &a=b.initial;
    const double hint=a.hint_k ? a.hint_k[row] : 0.;
    Point state{};
    if(!invert(table,final,a.target_j_kg[row],hint,a.minimum_k,a.maximum_k,state)) return -7;
    double inverse_weight=0.;
    for(int j=0;j<n;++j) inverse_weight+=final[j]*(1./table.species[j].weight_kg_per_kmol);
    const double p=a.pressure_pa[row], weight=1./inverse_weight;
    const double rho=p*weight/(table.shape.gas_constant*state.t);
    const double back=table.shape.gas_constant*(rho/weight)*state.t;
    if(!(rho>0.) || !isfinite(rho) || !isfinite(back) || fabs(back-p)>1.e-12*fmax(1.,p)) return -7;
    stats.temperature_k=state.t;
    stats.cp_j_kg_k=state.cp;
    stats.density_kg_m3=rho;
    return 0;
  }
};

__global__ void advance_intervals(Table table,Interval batch,double *pool,std::size_t width) {
  const auto &input=batch.initial;
  for(int row=blockIdx.x;row<input.count;row+=gridDim.x) {
    const auto base=static_cast<std::size_t>(row)*table.shape.species;
    const double *start=input.mass_fraction+base;
    const double duration=batch.duration_s[row];
    int status=input.status[row];
    // A rejected PH query leaves its result buffers untouched.
    const double rho=status ? 0. : input.density_kg_m3[row];
    Reactor reactor(table,pool+blockIdx.x*width,rho,batch.atol_kmol_kg);
    if(!status) {
      if(!(duration>0.) || !isfinite(duration) ||
         !reactor.initialize(input.temperature_k[row],start)) status=-2;
      else status=reactor.integrate(duration,batch.max_steps,
                     batch.initial_rate_kmol_kg_s ? batch.initial_rate_kmol_kg_s+base : nullptr);
    }
    if(!threadIdx.x) {
      if(!status) status=reactor.close(batch,row,start,batch.mass_fraction+base);
      reactor.stats.status=status;
      batch.report[row]=reactor.stats;
    }
    __syncwarp();
  }
}
