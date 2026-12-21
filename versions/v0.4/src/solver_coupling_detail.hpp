// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include "solver_projection_detail.hpp"
#include "solver_velocity_detail.hpp"

namespace hundun::v04::detail {

// First compressible sweep with PDF enthalpies and a transported mixture
// fraction. Storage includes two halos. Keep the old time level immutable.
// Each transport callback updates its field and the corresponding ghosts.
// Projection consumes the limited velocity, correction writes trial state.
// The caller discards all trial storage on failure.
struct CouplingState {
  PdfLayout box;
  const int* fluid;
  const float *density, *previous, *drhodp;
  float* centered;
  PredictorBoundary::Velocity velocity, midpoint;
  MomentumState::Field history;

  template<class Transport, class Project, class Correct>
  bool advance(SolverMode mode, float entry_limit, float predictor_limit,
               Transport transport, Project project, Correct correct) const {
    if (mode!=SolverMode::coast || !(entry_limit>0 && predictor_limit>0)) return false;
    for (int p=0; p<box.cells(); ++p) {
      centered[p]=centered_density(density[p],previous[p]);
      for (int d=0; d<3; ++d)
        midpoint[d][p]=.5f*(velocity[d][p]+history[d][p]);
    }
    auto limit = [&](float value) {
      limit_predictor(box,fluid,drhodp,velocity[0],velocity[1],velocity[2],value);
    };
    limit(entry_limit);
    // Field 3 is the pressure increment, field 4 the mixture fraction.
    for (int slot : {0,1,2,4})
      if (!transport(slot)) return false;
    limit(predictor_limit);
    if (!project() || !correct()) return false;
    // The next sweep limits the corrected cells again. Keep the fluxes
    // from the pressure update. A new predictor would change continuity.
    limit(predictor_limit);
    box.each(0,[&](const int*, int p, int) {
      centered[p]=centered_density(density[p],previous[p]);
    });
    return true;
  }
};

}  // namespace hundun::v04::detail
