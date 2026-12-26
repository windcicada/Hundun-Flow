// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include <filesystem>

namespace hundun::detail {
struct CoastBlock;
struct CoastMesh;
struct ReactingModel;
struct ReactingFields;
void start_tcr(CoastBlock&);
void init_tcr(CoastBlock&,const std::filesystem::path&,int step,bool resume);
void write_tcr_history(CoastBlock&,const std::filesystem::path&,int step);
void prepare_tcr(CoastBlock&,const CoastMesh&);
void report_tcr_thermal(CoastBlock&,float delta_t,float relative_rho);
bool mix_tcr(CoastBlock&,const ReactingModel&,const ReactingFields&,float& defect);
}
