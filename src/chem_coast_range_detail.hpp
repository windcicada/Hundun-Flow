// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "chem_activation.hpp"

#include <filesystem>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>

namespace hundun::detail {

// One selection per run, independent of the gas mechanism and field count.
// Old native CPU records used stored temperatures and a 600 K lower bound.
struct CoastActivation {
  ReactionRange range;
  bool min_explicit{}, max_explicit{}, legacy{};
  enum class Origin { input, native, original, physical };
  Origin origin{Origin::input};

  bool valid() const noexcept {
    return range.valid() && !range.upper_inclusive &&
           (legacy ? !min_explicit && !max_explicit &&
                     range.minimum_k==600. && range.maximum_k==3200. :
                     (min_explicit || range.minimum_k==ReactionRange{}.minimum_k) &&
                     (max_explicit || range.maximum_k==ReactionRange{}.maximum_k));
  }

  const char* source() const noexcept {
    switch (origin) {
    case Origin::native: return "native";
    case Origin::original: return "fortran_unrecorded";
    case Origin::physical: return "physical";
    default: return "input";
    }
  }

  void write(std::ostream& out) const {
    out<<"TEMP "<<std::setprecision(17)<<range.minimum_k<<' '<<range.maximum_k<<' '
       <<range.upper_inclusive<<' '<<min_explicit<<' '<<max_explicit<<' '<<legacy<<'\n';
  }

  void restore(std::istream& in,Origin from) {
    CoastActivation saved;
    if (from==Origin::native && in.eof()) {
      saved.legacy=true;
      saved.range.minimum_k=600.;
    } else {
      std::string tag;
      if (!(in>>tag>>saved.range.minimum_k>>saved.range.maximum_k>>saved.range.upper_inclusive
              >>saved.min_explicit>>saved.max_explicit>>saved.legacy) ||
          tag!="TEMP" || !saved.valid())
        throw std::runtime_error("invalid checkpoint reaction temperature");
      in>>std::ws;
      if (!in.eof()) throw std::runtime_error("trailing data after reaction temperature");
    }
    if ((min_explicit && range.minimum_k!=saved.range.minimum_k) ||
        (max_explicit && range.maximum_k!=saved.range.maximum_k))
      throw std::runtime_error("reaction temperature differs from checkpoint");
    saved.origin=from;
    *this=saved;
  }

  // Keep the original binary format. Write beside physical files in the
  // same staging directory and bind this note to the accepted clock.
  void save(const std::filesystem::path& dir,int step,float time) const {
    std::ofstream out(dir/"reaction.range");
    out<<step<<' '<<std::setprecision(9)<<time<<' ';
    write(out);
    out.close();
    if (!out) throw std::runtime_error("cannot save reaction temperature");
  }

  void physical(const std::filesystem::path& dir,int step,float time) {
    origin=Origin::original;
    const auto path=dir/"reaction.range";
    if (!std::filesystem::exists(path)) return;
    std::ifstream in(path);
    int saved{};
    float stamp{};
    if (!(in>>saved>>stamp)) throw std::runtime_error("invalid reaction temperature clock");
    // A Fortran continuation may have replaced files at a later clock.
    if (step==saved && stamp==time) restore(in,Origin::physical);
  }
};

}  // namespace hundun::detail
