// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "case.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <mpi.h>
#include <filesystem>
#include <fstream>
#include <limits>
#include <vector>

namespace hundun::detail {

// A record is borrowed for one callback. p is absolute; the two redundant
// conserved quantities check the receiving EOS and the enthalpy reference.
struct GasFieldPoint {
  double p{}, t{};
  Real3 u{};
  double rho{}, energy{};
  Span<double> y{};

  bool consistent(double density, double total_energy) const noexcept {
    return std::abs(density-rho)<=1.e-9*rho &&
           std::abs(total_energy-energy)<=1.e-9*std::max(p,std::abs(energy));
  }
  double total(double density,double h) const noexcept {
    return density*(h+.5*(u.x*u.x+u.y*u.y+u.z*u.z))-p;
  }
};

struct GasFieldPatch {
  Int3 shape{},begin{},n{},halo{};
  std::array<bool,3> periodic{};

  std::size_t index(Int3 q) const noexcept {
    return (std::size_t(q.z+halo.z)*(n.y+2*halo.y)+(q.y+halo.y))*(n.x+2*halo.x)+(q.x+halo.x);
  }
  std::size_t count() const noexcept {
    return std::size_t(n.x+2*halo.x)*(n.y+2*halo.y)*(n.z+2*halo.z);
  }
};

constexpr Status kInitialGasField{StatusCode::invalid_case,10521U};

// Rows are x-fast. The extra MPI cells use the same global source as their
// owners. Exterior continuation is temporary, before the physical closure.
template<class Consume>
Status read_gas_field(const std::filesystem::path& root,const GasFieldPatch& patch,
                      std::size_t independent,Consume consume) noexcept try {
  static_assert(sizeof(double)==8 && std::numeric_limits<double>::is_iec559);
  const auto b=patch.begin,g=patch.halo,n=patch.n,m=patch.shape;
  if (!independent || independent>=kGasSpeciesLimit) return kInitialGasField;
  const auto width=independent+7;
  const auto bytes=width*8;
  std::uint64_t length=bytes;
  for (auto extent:{m.x,m.y,m.z}) {
    if (extent<=0 || length>std::uint64_t(INT64_MAX)/extent) return kInitialGasField;
    length*=extent;
  }
  std::ifstream input(root/"initial.gas",std::ios::binary|std::ios::ate);
  if (!input || input.tellg()!=std::streamoff(length)) return kInitialGasField;
  std::ifstream mask;
  if (std::filesystem::exists(root/"fluid.d")) {
    mask.open(root/"fluid.d",std::ios::binary|std::ios::ate);
    if (!mask || mask.tellg()!=std::streamoff(length/bytes)) return kInitialGasField;
  }
  const std::uint16_t endian=1;
  const bool swap=*reinterpret_cast<const unsigned char*>(&endian)!=1;
  const auto global=[&](int i,int upper,unsigned d) {
    if (!patch.periodic[d]) return std::clamp(i,0,upper-1);
    const auto q=i%upper;
    return q<0?q+upper:q;
  };
  std::vector<double> row(width*(n.x+2*g.x));
  std::vector<char> marker(n.x+2*g.x,1);
  for (int z=-g.z;z<n.z+g.z;++z) for (int y=-g.y;y<n.y+g.y;++y) {
    const auto j=global(y+b.y,m.y,1), k=global(z+b.z,m.z,2);
    for (int x=-g.x;x<n.x+g.x;) {
      const int i=global(x+b.x,m.x,0);
      const auto offset=(std::uint64_t(k)*m.y+j)*m.x+i;
      const int count=x+b.x<0 && !patch.periodic[0]?1:std::min(n.x+g.x-x,m.x-i);
      auto* data=row.data()+(x+g.x)*width;
      input.seekg(std::streamoff(offset*bytes));
      if (!input.read(reinterpret_cast<char*>(data),std::streamsize(count*bytes)))
        return kInitialGasField;
      if (mask.is_open()) {
        mask.seekg(std::streamoff(offset));
        if (!mask.read(marker.data()+x+g.x,count)) return kInitialGasField;
      }
      x+=count;
    }
    for (int x=-g.x;x<n.x+g.x;++x) {
      auto* data=row.data()+(x+g.x)*width;
      if (swap) for (std::size_t i=0;i<width;++i) {
        auto* p=reinterpret_cast<unsigned char*>(data+i);
        std::reverse(p,p+8);
      }
      if (!marker[x+g.x]) {
        if (std::any_of(data,data+width,[](double v){return v!=0.;})) return kInitialGasField;
        continue;
      }
      GasFieldPoint point{data[0],data[1],{data[2],data[3],data[4]},data[5],data[6],
                          {data+7,independent}};
      if (marker[x+g.x]!=1 || !(point.p>0. && point.t>0. && point.rho>0.) ||
          !std::all_of(data,data+width,[](double a){return std::isfinite(a);}) ||
          !std::all_of(data+7,data+width,[](double a){return a>=0. && a<=1.;}))
        return kInitialGasField;
      const auto status=consume(Int3{x,y,z},point);
      if (!status) {
        std::fprintf(stderr,"INITIAL_FIELD cell=%d,%d,%d p=%.12g T=%.12g rho=%.12g rhoE=%.12g\n",
                     global(x+b.x,m.x,0),j,k,point.p,point.t,point.rho,point.energy);
        return status;
      }
    }
  }
  return {};
} catch (...) { return kInitialGasField; }

// Both integrators report their actual initialized conserved totals, after
// applying the pressure reference or assembling rhoE. This is not the
// estimate printed while preparing the input.
inline Status gas_field_totals(MPI_Comm comm,const double* values) noexcept {
  std::array<double,5> sum{};
  int rank{};
  if(MPI_Allreduce(values,sum.data(),5,MPI_DOUBLE,MPI_SUM,comm)!=MPI_SUCCESS ||
     MPI_Comm_rank(comm,&rank)!=MPI_SUCCESS)
    return {StatusCode::mpi_failure,10521U};
  if(!(sum[0]>0.) || !std::all_of(sum.begin(),sum.end(),[](double a){return std::isfinite(a);}))
    return kInitialGasField;
  if(rank==0)
    std::fprintf(stdout,"INITIAL_GAS mass_kg=%.17g px_kg_m_s=%.17g py_kg_m_s=%.17g "
                        "pz_kg_m_s=%.17g total_energy_j=%.17g\n",
                 sum[0],sum[1],sum[2],sum[3],sum[4]);
  return {};
}

}  // namespace hundun::detail
