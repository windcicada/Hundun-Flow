// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


#if defined(HUNDUN_COAST_RUNTIME) && defined(HUNDUN_CUDA)

#include "app_step_detail.hpp"
#include "device_setup_detail.hpp"

#include <algorithm>
#include <vector>

namespace hundun::detail::device {
namespace {

// Material tables use the same species order as the linked JL4 reactor.
// Keep the two sets of molecular weights and the two polynomial bases.
bool pack_model(CoastBlock& a,const ReactingModel& model,material::Model& m) {
  const auto& th=model.thermal;
  const auto& reactor=model.reactor;
  const auto& mech=reactor.mechanism;
  const ReactingStreams streams{*a.f("f_c1"),*a.f("f_h1"),*a.f("f_o2")};
  if (!*a.i("bilger_format") || !(streams.denominator()>0.f) ||
      !(model.reference_pressure>0. && model.solver.relative>0. && model.solver.max_steps>0 &&
        th.gas_constant>0. && th.maximum_temperature>th.minimum_temperature &&
        th.minimum_temperature>0.) || th.cold.component>=JlSpecies::count) return false;

  m.reference=model.reference_pressure;
  m.rtol=model.solver.relative;
  m.max_steps=model.solver.max_steps;
  m.gas_constant=th.gas_constant;
  m.minimum=th.minimum_temperature;
  m.maximum=th.maximum_temperature;
  m.table_only=th.table_only;
  m.edge=th.cold.edge;
  m.cold_component=int(th.cold.component);
  std::copy(th.cold.shift.begin(),th.cold.shift.end(),m.shift);
  m.cd=*a.f("pdf_mix_cd_value");
  if (a.scheme_d) {
    m.threshold=*a.d("tcr_da");
    m.tolerance=*a.d("tcr_weak");
    // The fourth row maps the transported molar composition to progress.
    const double* map=a.arrays.at("tcr_map").get<double>(5*JlSpecies::count);
    std::copy_n(map+3*JlSpecies::count,JlSpecies::count,m.progress);
  }
  for (std::size_t i=0;i<reactor.fuel.size();++i) {
    if (reactor.fuel[i]>=JlSpecies::count) return false;
    m.fuel[i]=int(reactor.fuel[i]);
  }
  for (int j=0;j<JlSpecies::count;++j) {
    m.atol[j]=model.solver.absolute[j];
    m.formation[j]=reactor.formation[j];
    m.weight[j]=mech.weight[j];
    const auto& k=mech.species[j];
    auto& rate=m.kinetic[j];
    rate.weight=k.weight;
    rate.split=k.split;
    std::copy(k.low.begin(),k.low.end(),rate.low);
    std::copy(k.high.begin(),k.high.end(),rate.high);
    const auto& row=th.table[j];
    auto& eos=m.thermal[j];
    eos.split=row.split;
    std::copy(row.low.begin(),row.low.end(),eos.low);
    std::copy(row.high.begin(),row.high.end(),eos.high);
    if (!(m.atol[j]>0. && m.weight[j]>0. && rate.weight>0.)) return false;
  }
  for (std::size_t i=0;i<mech.reaction.size();++i) {
    const auto& r=mech.reaction[i];
    m.reaction[i]={r.a,r.b,r.ta};
  }
  m.carbon=streams.carbon;
  m.hydrogen=streams.hydrogen;
  m.oxygen=streams.oxygen;
  return true;
}

bool bind_patch(Arena& arena,CoastBlock& a,material::Patch& patch) {
  const auto bc=predictor_boundary(a);
  if (bc.fields!=a.pdf.patch_width() || a.low("fsth")!=1 || bc.box.cells()!=a.n)
    return false;
  const int count=2*(a.nx*a.ny+a.ny*a.nz+a.nz*a.nx);
  std::vector<int> face;
  std::vector<float> values;
  face.reserve(4*std::size_t(count));
  values.reserve(std::size_t(count)*bc.fields);
  unsigned cuts=0;
  bc.faces([&](int side,int slot,int p,int q,int mark) {
    if (mark==-100) {
      cuts|=1u<<side;
      return;
    }
    face.insert(face.end(),{side,p,q,mark});
    const float* data=bc.data[side]+std::size_t(slot)*bc.fields;
    values.insert(values.end(),data,data+bc.fields);
  });
  // The only supported split is a full x cut. A partial cut, transverse
  // interface or missing physical face cannot become a boundary condition.
  if (face.empty() || cuts>=4) return false;
  patch={int(face.size()/4),bc.fields,arena.init(face),arena.init(values),cuts};
  return patch.valid(a.nx,a.ny,a.nz);
}

}  // namespace

bool bind_material(Arena& arena,CoastBlock& a,const CaseConfig& c,
                   const ReactingModel& model,GasStep& step) {
  // Both inlet decks use acoustic pressure work. Only IEM imports absolute
  // pressure and puts the mixing source directly in the PDF equations.
  if (c.spray || a.liquid || a.shared || a.variable_gas || model.gas ||
      !a.acoustic || !model.acoustic || !a.mean_outlet || a.radiation_outlet ||
      a.scheme_d!=model.scheme_d || a.archive_absolute!=model.compressible ||
      a.scheme_d==a.archive_absolute ||
      a.pdf.fields!=JlSpecies::fields || a.pdf.species!=JlSpecies::count ||
      a.pdf.scalars!=JlSpecies::slots || a.pdf.reordered) return false;
  material::Model data{};
  if (!pack_model(a,model,data) || !bind_patch(arena,a,step.patch)) return false;

  const int n=a.n,inside=a.nx*a.ny*a.nz;
  auto& in=step.gas;
  in.model=arena.init(&data,1);
  step.absolute=arena.make<float>(n);
  in.absolute=step.absolute;
  in.previous=step.start.old_density;
  in.viscosity=step.start.molecular;
  in.sgs=step.start.turbulent;
  for (int j=0;j<3;++j) in.position[j]=step.input.axis[j].coordinate;

  auto& s=step.reactors;
  if (a.scheme_d) {
    in.weight=arena.init(a.arrays.at("tcr_weight").get<double>(6*n),6*n);
    in.color=arena.init(a.arrays.at("tcr_color").get<int>(n),n);
    s.choice=arena.zero<material::Choice>(n);
  }
  const int capacity=JlSpecies::fields*inside;
  s.full=n;
  s.inside=inside;
  s.workers=std::min(capacity,1024);
  s.list=arena.make<int>(capacity);
  s.index=arena.make<int>(capacity);
  s.offsets=arena.make<int>(material::groups(inside));
  s.product=arena.make<material::Product>(capacity);
  s.memory=arena.make<material::Memory>(s.workers);
  s.report=arena.make<material::Report>(1);
  s.centered=step.start.mid_density;
  s.variance=arena.zero<float>(JlSpecies::components*n);
  s.heat=arena.zero<float>(n);
  return true;
}

}  // namespace hundun::detail::device

#endif
