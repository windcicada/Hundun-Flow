// SPDX-License-Identifier: Apache-2.0
#include "io_case_files_detail.hpp"
#include "chem_material_detail.hpp"
#include "thermo_input_detail.hpp"

#include <sstream>

namespace hundun::case_input {

// Only rank zero reads the source. The typed broadcast carries the original
// one-sided cp/R samples, so no rank relaxes the standalone table checks.
Status read_case_material(int root,const fs::path& directory,int rank,
                          const std::string& data,ValidatedModel& model) {
  auto& spec=model.thermophysics;
  if (data.rfind("HUNDUN_GAS_MATERIAL_V1",0)!=0)
    return detail::parse_thermophysical_text(data,spec) ? Status{} : invalid_case(detail_json_value);
  const auto& r=model.reaction;
  std::istringstream tokens(data);
  std::string marker,key,closure,law,transport,end,extra;
  if (!(tokens>>marker>>key>>closure>>law>>transport>>end) || tokens>>extra ||
      marker!="HUNDUN_GAS_MATERIAL_V1" || key!="closure" || law!="transport" ||
      (transport!="wilke_reference" && transport!="mixture") || end!="end" ||
      r.mode==ReactionMode::none ||
      r.representation!=ReactionSpec::Representation::direct_cantera)
    return invalid_case(detail_json_value);
  fs::path file;
  UniqueFd yaml;
  struct stat info {};
  const auto checked=open_direct_file(root,r.mechanism_file.generic_string(),
      ".yaml",rank,file,yaml,info);
  if (!checked) return checked;
  if (info.st_size<=0 || std::uint64_t(info.st_size)>detail::kMaxThermophysicalFileBytes)
    return invalid_case(detail_reference_too_large);
  detail::GasMechanism gas;
  const auto bound=gas.open(directory/file,r.phase,r.mechanism_sha256,closure,spec);
  if (!bound) return bound;
  spec.mixture_transport=transport=="mixture";
  std::size_t k{};
  for (const auto& field:model.transported_scalars) {
    if (field.role!=TransportedScalarRole::species) continue;
    if (k+1>=gas.names().size() || field.stable_name!=gas.names()[k++])
      return invalid_case(detail_json_value);
  }
  if (k+1!=gas.names().size()) return invalid_case(detail_json_value);
  return {};
}

}  // namespace hundun::case_input
