// SPDX-License-Identifier: Apache-2.0
#pragma once

namespace hundun::detail {

struct CoastBlock;
struct ReactingModel;
class GasPhase;

// A new initial condition requires a recovered physical JL4 state. With
// resume=true, allocate only the layout and convert static inlet data.
// On local failure discard the block. Agree on success before sync_gas.
void remap_gas(CoastBlock& a,const ReactingModel& model,GasPhase& phase,bool resume=false);

// Collective on a.comm, including on restart. Establish the oxidizer
// reference on every rank. Only a new initial condition seeds histories.
void sync_gas(CoastBlock& a,GasPhase& phase);

} // namespace hundun::detail
