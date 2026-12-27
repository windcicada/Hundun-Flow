// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include "device_chem_rates.cuh"
#include <cfloat>

namespace hundun::detail::device::material {

// Fixed-leading-coefficient BDF, orders 1..5, positive integration interval.
// The controller follows the DVODE MF=22 contract of JlVode (Brown, Byrne
// and Hindmarsh, SIAM J. Sci. Stat. Comput. 10, 1038-1051). All memory,
// including the saved Jacobian and Nordsieck history, belongs to one lane.
struct Bdf {
  const Model& model;
  const Rates& kinetics;
  Memory& data;
  Work& stats;
  int order=1, wait=2, factored=-1, differentiated=-1;
  double h=0., past[6]{}, inverse[7]{}, correction[7]{};
  double chord=0., rate=1., reciprocal=1., previous_order_factor=0.;
  double scale[6]{}, test=0., lower=0., higher=0., order_factor=0.;

  __device__ void evaluate(const double* y,double* f) {
    kinetics.evaluate(model,y,f);
    ++stats.evaluations;
  }
  __device__ bool weights() {
    for(int i=0;i<7;++i) {
      const double value=model.rtol*fabs(data.z[0][i])+model.atol[i];
      if(!(value>0.) || !isfinite(value))return false;
      inverse[i]=1./value;
    }
    return true;
  }
  __device__ double norm(const double* x) const {
    double sum=0.;
    for(int i=0;i<7;++i) {
      const double a=x[i]*inverse[i];
      sum+=a*a;
    }
    return sqrt(sum/7.);
  }

  // Estimate the second time derivative along the initial tangent.
  __device__ double initial(const double* y,const double* f,double dt) {
    const double lo=100.*(DBL_EPSILON*dt);
    double hi=.1*dt;
    for(int i=0;i<7;++i) {
      const double change=.1*fabs(y[i])+model.atol[i];
      if(fabs(f[i])*hi>change)hi=change/fabs(f[i]);
    }
    double guess=sqrt(lo*hi);
    if(hi<lo)return guess;
    for(int k=0;k<4;++k) {
      double x[7],df[7];
      for(int i=0;i<7;++i)x[i]=y[i]+guess*f[i];
      evaluate(x,df);
      for(int i=0;i<7;++i)df[i]=(df[i]-f[i])/guess;
      const double d=norm(df);
      const double value=d*hi*hi>2. ? sqrt(2./d) : sqrt(guess*hi);
      const double factor=value/guess;
      if(k==3 || (factor>.5 && factor<2.)){guess=value;break;}
      if(k>0 && value>2.*guess)break;
      guess=value;
    }
    return fmin(hi,fmax(lo,.5*guess));
  }

  __device__ void differentiate(const double* f) {
    ++stats.jacobians;
    differentiated=stats.steps;
    double x[7],diff[7];
    for(int i=0;i<7;++i)x[i]=data.z[0][i];
    double floor=1000.*h*DBL_EPSILON*7.*norm(f);
    if(floor==0.)floor=1.;
    for(int col=0;col<7;++col) {
      const double saved=x[col];
      const double dx=fmax(sqrt(DBL_EPSILON)*fabs(saved),floor/inverse[col]);
      x[col]=saved+dx;
      evaluate(x,diff);
      const double inv=1./dx;
      for(int i=0;i<7;++i)data.jacobian[col][i]=(diff[i]-f[i])*inv;
      x[col]=saved;
    }
  }

  // Column-major dense partial pivoting. Only exchange the trailing
  // submatrix. Forward substitution below applies the same row swaps.
  __device__ bool factor() {
    auto& a=data.factor;
    for(int j=0;j<7;++j) {
      for(int i=0;i<7;++i)a[j][i]=(-h*reciprocal)*data.jacobian[j][i];
      a[j][j]+=1.;
    }
    for(int k=0;k<7;++k) {
      int p=k;
      for(int i=k+1;i<7;++i)if(fabs(a[k][i])>fabs(a[k][p]))p=i;
      if(a[k][p]==0. || !isfinite(a[k][p]))return false;
      data.pivot[k]=p;
      const double inv=-1./a[k][p];
      const double temp=a[k][p];
      a[k][p]=a[k][k];a[k][k]=temp;
      for(int i=k+1;i<7;++i)a[k][i]*=inv;
      for(int j=k+1;j<7;++j) {
        const double u=a[j][p];
        a[j][p]=a[j][k];a[j][k]=u;
        for(int i=k+1;i<7;++i)a[j][i]+=u*a[k][i];
      }
    }
    return true;
  }
  __device__ void substitute(double* rhs) const {
    const auto& a=data.factor;
    for(int k=0;k<6;++k) {
      const int p=data.pivot[k];
      const double v=rhs[p];rhs[p]=rhs[k];rhs[k]=v;
      for(int i=k+1;i<7;++i)rhs[i]+=v*a[k][i];
    }
    for(int k=6;k>=0;--k) {
      rhs[k]/=a[k][k];
      for(int i=0;i<k;++i)rhs[i]-=rhs[k]*a[k][i];
    }
  }

  // A stale factorization can be refreshed first from the saved J and
  // then by evaluating a fresh J. Each attempt has its own Newton history.
  __device__ bool correct(int rejected,double& error) {
    bool rebuild=rejected!=0 || !stats.steps || fabs(chord-1.)>.3 || stats.steps>=factored+20;
    bool new_jacobian=!stats.steps || stats.steps>differentiated+50 || rejected==1;
    for(int pass=0;pass<3;++pass) {
      double rhs[7],y[7],update[7];
      for(int i=0;i<7;++i){y[i]=data.z[0][i];correction[i]=0.;}
      evaluate(y,rhs);
      const bool fresh=rebuild && new_jacobian;
      if(rebuild) {
        if(fresh)differentiate(rhs);
        factored=stats.steps;
        chord=rate=1.;
        if(!factor())return false;
      }
      double last=0.;
      for(int n=0;n<3;++n) {
        for(int i=0;i<7;++i)
          update[i]=(reciprocal*h)*rhs[i]-(reciprocal*data.z[1][i]+correction[i]);
        substitute(update);
        if(chord!=1.) {
          const double gain=2./(1.+chord);
          for(int i=0;i<7;++i)update[i]*=gain;
        }
        const double d=norm(update);
        if(!isfinite(d))return false;
        for(int i=0;i<7;++i) {
          correction[i]+=update[i];
          y[i]=data.z[0][i]+correction[i];
        }
        if(n)rate=fmax(.3*rate,d/last);
        if(d*fmin(1.,rate)/(.1*test)<=1.) {
          error=(n ? norm(correction) : d)/test;
          return isfinite(error);
        }
        if(n==2 || (n>0 && d>2.*last))break;
        last=d;
        evaluate(y,rhs);
      }
      if(fresh)return false;
      rebuild=true;
      new_jacobian=fabs(chord-1.)<.2 || stats.steps>differentiated+50;
    }
    return false;
  }

  __device__ void coefficients() {
    // Correction polynomial from the recent mesh, with the last root
    // adjusted to keep the leading BDF coefficient independent of h.
    for(int j=0;j<6;++j)scale[j]=j<2 ? 1. : 0.;
    double alpha=-1.,mesh=-1.,span=h,actual=1.,adjusted=1.;
    for(int j=2;j<=order;++j) {
      alpha-=1./j;
      span+=past[j-2];
      actual=h/span;
      adjusted=actual;
      if(j==order) {
        adjusted=-scale[1]-alpha;
        mesh=-scale[1]-actual;
      }
      for(int i=j;i>0;--i)scale[i]+=scale[i-1]*adjusted;
    }
    const double a=1.-mesh+alpha,b=1.+order*a;
    test=fabs(alpha*b/a);
    order_factor=fabs(b/(scale[order]*actual/adjusted));
    if(wait==1) {
      if(order>1) {
        const double v=alpha+1./order;
        lower=fabs((v/(1.-(mesh+actual)+v))/(adjusted/scale[order]));
      }
      if(order<5) {
        const double r=h/(span+past[order-1]);
        const double v=alpha-1./(order+1);
        higher=fabs((b/(1.-(mesh-r)+v))*r*(order+2)*v);
      }
    }
    const double next=1./scale[1];
    chord*=next/reciprocal;
    reciprocal=next;
  }

  __device__ void change_order(int next) {
    if(next==order)return;
    auto& z=data.z;
    double poly[6]={0.,0.,1.};
    const bool increase=next>order;
    double span=increase ? h : 0.,previous=1.,alpha=-1.,mesh=1.,product=1.;
    const int degree=increase ? order : order-1;
    for(int j=2;j<=degree;++j) {
      span+=past[increase ? j-1 : j-2];
      const double relative=span/h;
      for(int k=j;k>=2;--k)
        poly[k]=poly[k]*(increase ? previous : relative)+poly[k-1];
      previous=relative;
      if(increase) {
        product*=relative;
        alpha-=1./j;
        mesh+=1./relative;
      }
    }
    if(increase) {
      const double factor=(-alpha-mesh)/product;
      for(int i=0;i<7;++i)z[next][i]=factor*z[5][i];
    }
    for(int j=2;j<=degree;++j)
      for(int i=0;i<7;++i)z[j][i]+=(increase ? poly[j] : -poly[j])*z[degree+1][i];
    order=next;
    wait=order+1;
  }
  __device__ void resize(double r) {
    double power=1.;
    for(int j=1;j<=order;++j) {
      power*=r;
      for(int i=0;i<7;++i)data.z[j][i]*=power;
    }
    h*=r;
    chord*=r;
  }
  __device__ void predict(double sign) {
    for(int stage=order-1;stage>=0;--stage)
      for(int j=stage;j<order;++j)
        for(int i=0;i<7;++i)data.z[j][i]+=sign*data.z[j+1][i];
  }
  __device__ static double multiplier(double d,int k) {
    return 1./(pow(d,1./k)+1.e-6);
  }
  __device__ void adapt(double error,bool retry) {
    auto& z=data.z;
    --wait;
    if(order<5 && wait==1) {
      for(int i=0;i<7;++i)z[5][i]=correction[i];
      previous_order_factor=order_factor;
    }
    if(retry){if(wait<2)wait=2;return;}
    double growth=multiplier(6.*error,order+1);
    int next=order;
    if(wait==0) {
      wait=2;
      const double down=order>1 ? multiplier(6.*(norm(z[order])/lower),order) : 0.;
      double up=0.;
      if(order<5) {
        const double ratio=h/past[1];
        double power=ratio;
        for(int j=1;j<=order;++j)power*=ratio;
        const double gain=(order_factor/previous_order_factor)*power;
        double diff[7];
        for(int i=0;i<7;++i)diff[i]=correction[i]-gain*z[5][i];
        up=multiplier(10.*(norm(diff)/higher),order+2);
      }
      if(up>growth && up>down) {
        growth=up;
        next=order+1;
        for(int i=0;i<7;++i)z[5][i]=correction[i];
      } else if(down>growth){growth=down;next=order-1;}
    }
    if(growth>=1.5) {
      change_order(next);
      resize(fmin(growth,stats.steps==1 ? 1.e4 : 10.));
    }
  }

  // ITASK=1 permits the last accepted step to pass dt. Return its
  // interpolated state at exactly dt, never a clipped final internal step.
  __device__ int integrate(const double* start,double dt,double* result) {
    stats={};
    if(!(dt>0. && isfinite(dt)) || model.max_steps<=0)return -3;
    auto& z=data.z;
    for(int i=0;i<7;++i)z[0][i]=start[i];
    if(!weights())return -6;
    evaluate(start,z[1]);
    h=initial(start,z[1],dt);
    past[0]=h;
    for(int i=0;i<7;++i)z[1][i]*=h;
    double t=0.;
    while(stats.steps<model.max_steps) {
      if(!weights())return -6;
      if(!(DBL_EPSILON*norm(z[0])<=1.))return -2;
      int errors=0,failures=0,rejected=0;
      double error=0.;
      for(;;) {
        if(!(h>0. && isfinite(h)))return -4;
        predict(1.);
        coefficients();
        if(!correct(rejected,error)) {
          predict(-1.);
          if(++failures>=10)return -5;
          rejected=1;
          resize(.25);
          continue;
        }
        if(error<=1.)break;
        predict(-1.);
        rejected=2;
        if(++errors>=7)return -4;
        if(errors<3) {
          const double r=fmax(.1,multiplier(6.*error,order+1));
          resize(errors==1 ? r : fmin(.2,r));
        } else if(order>1) {
          change_order(order-1);
          resize(.1);
        } else {
          h*=.1;
          past[0]=h;
          evaluate(z[0],z[1]);
          for(int i=0;i<7;++i)z[1][i]*=h;
          wait=10;
        }
      }
      ++stats.steps;
      t+=h;
      for(int j=order;j>0;--j)past[j]=past[j-1];
      past[0]=h;
      for(int j=0;j<=order;++j)
        for(int i=0;i<7;++i)z[j][i]+=scale[j]*correction[i];
      if(t>=dt) {
        const double x=(dt-t)/h;
        for(int i=0;i<7;++i) {
          double value=z[order][i];
          for(int j=order-1;j>=0;--j)value=z[j][i]+x*value;
          if(!isfinite(value))return -5;
          result[i]=value;
        }
        return 2;
      }
      adapt(error,rejected!=0);
    }
    return -1;
  }
};

}  // namespace hundun::detail::device::material
