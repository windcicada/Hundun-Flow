// SPDX-License-Identifier: Apache-2.0
#include "io_combustor_detail.hpp"
#include "app_identity_detail.hpp"
#include "io_output_detail.hpp"

#include <cstdio>
#include <fstream>
#include <set>
#include <stdexcept>

namespace hundun::detail {
namespace fs = std::filesystem;
namespace {

constexpr auto name = "case_inputs.json";

std::string record(const fs::path& path) {
  if (!fs::exists(path)) return {};
  const auto count = fs::file_size(path);
  if (!count || count > 4096) throw std::invalid_argument("invalid case_inputs.json");
  std::string data(static_cast<std::size_t>(count), '\0');
  std::ifstream f(path, std::ios::binary);
  if (!f.read(data.data(), static_cast<std::streamsize>(count)))
    throw std::runtime_error("cannot read case_inputs.json");
  return data;
}

std::string inputs(const fs::path& root, const std::vector<std::string>& args) {
  // Pressure initial values and regional overrides live in run.json.
  // Hash their parsed values, not paths, schedules or stopping controls.
  std::string initial,field;
  for (std::size_t i=2; i+1<args.size(); i+=2)
    if (args[i]=="--initial-field") field=args[i+1];
    else if (args[i]=="--initial-state" || args[i]=="--initial-region")
      initial += args[i] + " " + args[i+1] + "\n";
  RuntimeSha256Digest sha{};
  if (!runtime_sha256_bytes({reinterpret_cast<const std::uint8_t*>(initial.data()),
                            initial.size()}, sha))
    throw std::runtime_error("cannot identify the initial state");
  std::string text = R"({"schema":1,"initial_sha256":")";
  text += sha.data();
  text += R"(","files":{)";
  if (!field.empty()) {
    if (!runtime_sha256_file(root/"initial.gas",sha) || field!=sha.data())
      throw std::invalid_argument("invalid initial gas file or digest");
    text += R"("initial.gas":")" + field + R"(")";
  }
  bool comma = !field.empty();
  for (const auto* file : {"material.json", "mechanism.yaml", "case.json",
                           "supersonic.json", "thermophysics.d", "axes.dat",
                           "fluid.d", "walls.d", "inlets.d", "liquid.asset"}) {
    if (!fs::exists(root/file)) continue;
    if (!runtime_sha256_file(root/file, sha))
      throw std::runtime_error(std::string("cannot identify ") + file);
    if (comma) text += ',';
    text += '"';
    text += file;
    text += R"(":")";
    text += sha.data();
    text += '"';
    comma = true;
  }
  return text + "}}\n";
}

void write(const fs::path& path, std::string_view text) {
  if (!output_write_file(path, reinterpret_cast<const std::uint8_t*>(text.data()),
                         text.size(), OutputFileMode::exclusive))
    throw std::runtime_error("cannot create " + path.string());
}

}  // namespace

void write_case_inputs(const fs::path& root, const std::vector<std::string>& args) {
  write(root/name, inputs(root, args));
}

std::string check_case_inputs(const fs::path& root, const std::vector<std::string>& args,
                              const fs::path& previous) {
  const auto saved = record(root/name);
  if (!saved.empty() && saved!=inputs(root, args))
    throw std::invalid_argument("prepared files or initial state changed; prepare a new case");
  if (!previous.empty()) {
    const auto prior = record(previous/name);
    if (!prior.empty() && saved!=prior)
      throw std::invalid_argument("restart run and prepared case have different physical inputs");
    if (prior.empty())
      std::fprintf(stderr, "CASE_INPUTS previous=unrecorded, native restart checks apply\n");
  }
  if (saved.empty())
    std::fprintf(stderr, "CASE_INPUTS prepared=unrecorded, using legacy checks\n");
  return saved;
}

// Density initial values are part of supersonic.json. A single view can
// span multiple native restarts, so a match on just the last plot is unsafe.
std::string projected_case_inputs(const fs::path& root,int count,const char* const* plots) {
  if (!fs::exists(root/name)) return {};
  const auto saved=check_case_inputs(root,{}, {});
  bool complete=count>0;
  std::set<fs::path> seen;
  for (int i=0;i<count;++i) {
    const auto plot=fs::canonical(plots[i]);
    if (!fs::exists(plot/"Hundun")) complete=false;
    const auto run=plot.parent_path();
    if (!seen.insert(run).second) continue;
    const auto other=record(run/name);
    if (other.empty()) complete=false;
    else if (saved!=other)
      throw std::invalid_argument("plot and prepared case have different physical inputs");
  }
  return complete?saved:std::string{};
}

Status publish_case_inputs(const fs::path& output, std::string_view content) noexcept try {
  if (content.empty()) return {};
  if (!fs::create_directories(output))
    throw std::invalid_argument("choose a new output directory");
  write(output/name, content);
  return {};
} catch (const std::exception& e) {
  std::fprintf(stderr, "CASE_INPUTS %s\n", e.what());
  return {StatusCode::io_failure, 10510U};
}

}  // namespace hundun::detail
