// SPDX-License-Identifier: Apache-2.0
#include "io_deck_detail.hpp"

namespace hundun::detail::combustor {
namespace {
void state(std::ostream& out,const Setup& s,const State& q) {
  out<<R"({"pressure_pa":)"<<q.pressure<<R"(,"temperature_k":)"<<q.temperature
     <<R"(,"velocity_m_s":)";
  triple(out,q.velocity);
  out<<R"(,"mass_fractions":)";
  fractions(out,s,s.streams.at(q.stream));
  out<<'}';
}
}  // namespace

void write_density(const Setup& s,const Path& staging) {
  auto out=file(staging/"supersonic.json");
  out<<R"({"solver":"all_speed","units":"SI","scheme":"muscl","cfl":0.42,
"transport":{"model":"mixture"},"chemistry":{"model":"constant_volume"},
"mechanism":{"file":"mechanism.yaml","phase":)"<<quote(s.phase)
     <<R"(},"closure":)"<<quote(s.closure)<<R"(,"cells":)";
  triple(out,s.cells);
  out<<R"(,"length_m":)";
  triple(out,s.length);
  out<<R"(,"origin_m":)";
  triple(out,s.origin);
  if(!s.axes_digest.empty()) out<<R"(,"axes_file":"axes.dat")";
  out<<R"(,"initial":)";
  state(out,s,s.initial);
  out<<R"(,"boundaries":{)";
  for(unsigned i=0;i<s.faces.size();++i) {
    const auto& face=s.faces[i];
    out<<(i?",\n":"\n")<<quote(sides[i])<<R"(:{"type":)";
    switch(face.kind) {
      case Port::inlet:
        out<<R"("characteristic","state":)";
        state(out,s,face.state);
        break;
      case Port::pressure_outlet:
        out<<R"("pressure_outlet","pressure_pa":)"<<face.state.pressure<<R"(,"state":)";
        state(out,s,face.state);
        break;
      case Port::slip: out<<R"("slip")"; break;
      case Port::no_slip: out<<R"("no_slip")"; break;
      case Port::periodic: out<<R"("periodic")"; break;
    }
    out<<'}';
  }
  out<<'}';
  if(s.spray) write_spray_input(out,s);
  out<<"}\n";
  out.close();
}
}  // namespace hundun::detail::combustor
