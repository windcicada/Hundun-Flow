// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once

#include <filesystem>

namespace hundun::detail {

struct CoastBlock;
struct ReactingModel;

// The mechanism directory contains chemistry.d, therm.d and linkfile.d.
// This local read does not synchronize ranks. Agree on success before recovery.
bool read_coast_chemistry(CoastBlock&, ReactingModel&,
                          const std::filesystem::path& fuel, float pressure);

// First import of a physical PDF checkpoint only. Collective on the block
// communicator. Seed the thermal properties and prepare scalar halos first.
bool recover_coast_chemistry(CoastBlock&, const ReactingModel&);

}  // namespace hundun::detail
