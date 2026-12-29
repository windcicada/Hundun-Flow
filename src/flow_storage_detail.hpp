// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Year.M: 2026.12
#pragma once
namespace hundun::detail {
struct CoastBlock;
struct FlowWork;
struct FlowSweep;
struct PredictorBoundary;
struct CorrectionGrid;
struct CoastCpu;
bool project_storage(CoastBlock&,FlowWork&,const PredictorBoundary&,FlowSweep&,
                     const CorrectionGrid&,float* const*,bool,CoastCpu*);
bool sample_outlet_sound(CoastBlock&);
bool report_exit(CoastBlock&,bool accepted);
bool report_inventory(CoastBlock&,bool accepted);
bool report_moment(CoastBlock&,const float* incoming,const double* shift);
void outlet_moments(CoastBlock&,const PredictorBoundary&);
bool start_storage(CoastBlock&,bool resume,bool resident);
bool prepare_storage(CoastBlock&,FlowWork&);
bool transport_moment(CoastBlock&,const float* const*,double* shift,bool refine);
bool commit_moment(CoastBlock&,const double* shift);
bool refresh_storage(CoastBlock&,FlowWork&,bool commit,bool trace=false);
} // namespace hundun::detail
