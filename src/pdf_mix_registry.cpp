// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "pdf_mix_registry_detail.hpp"

namespace hundun::comb {
// The ID is diagnostic only. Existing cases and archives identify the model
// by the reaction, ensemble control and c_z.
const MixingEntry<Iem> kIem{
    1U, "iem", ReactionMode::esf_tpdf, TcrMode::off, "off"};
} // namespace hundun::comb
