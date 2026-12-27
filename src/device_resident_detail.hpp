// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#pragma once
#include "device_detail.hpp"
#include <cstddef>

namespace hundun::detail::device {

// The slot order is the input's. flow is the first PDF slot. fields counts
// physical realizations only. Reserve extra slots explicitly, never as species.
struct Layout {
  int slots, flow, species, fields;
  bool tcr;
};

// All spatial arrays include two ghost layers. n is the full cell count.
// f and face are plane-major. The other tuples are adjacent per cell.
template<class F,class D,class I>
struct Planes {
  F *f;                        // [slot,p], PDF in kmol/kg and J/kg
  F *face;                     // [axis,p], oriented mass flux kg/s
  F *rho,*p,*temp;             // kg/m^3, gauge Pa, K
  F *dpdt,*drhodt,*drhodp;     // Pa/s, kg/(m^3 s), kg/(m^3 Pa)
  F *q,*eps;                   // m^2/s^2, W/m^3
  F *density,*temperature,*hdot; // [p,0..fields], kg/m^3, K, W/m^3
  F *mean;                     // [p,0..species], kmol/kg and J/kg
  F *noise;                    // [axis,physical field-1], dimensionless
  D *mass,*tail;               // H kg/m^3, [p,physical field-1] h low part J/kg
  D *rate;                     // [p,0..species], kmol/(kg s)
  D *root;                     // optional [p,3] TCR state
  D *outlet;                   // mean outlet reference speed m/s
  I *branch;                   // optional [p] signed TCR branch
  I *random;                   // native generator words
};
using Fields=Planes<float,double,int>;
using History=Planes<const float,const double,const int>;

// Native state is packed once on input and unpacked only at a snapshot.
// The opaque image is staging memory, not a replacement checkpoint format.
std::size_t image_bytes(Layout layout,int full) noexcept;
Fields fields(Layout layout,int full,void* aligned_image) noexcept;

enum class Use { setup, advance, exchange, report, output, count };
struct Traffic {
  std::uint64_t upload,download,local;
  unsigned copies,waits;
};
struct Ledger {
  Traffic use[static_cast<int>(Use::count)];
  std::uint64_t peak;  // explicit live device allocations, includes Block
  unsigned allocations,solves,equations,projections,commits,discards;
};
struct Result {
  Answer lane[width];
  float residual[width];      // max |b-Ax|, absolute, evaluated on returned x
};

// Stage times use the same stream as the equations. They include waits
// between launches. Read them only after the final event has completed.
enum class Stage { boundary,transport,mix,react,thermal,momentum,pressure,observe,linear,count };
struct Times {
  double seconds[int(Stage::count)]{};
  int solves{};
  double operator[](Stage s) const {return seconds[int(s)];}
  double projection() const {return (*this)[Stage::pressure]+(*this)[Stage::linear];}
  double solve_mean() const {return solves ? (*this)[Stage::linear]/solves : 0.;}
};

// Owns an independent block and two images. No host array is retained.
// Seed exactly once. No operator may write to the committed image.
struct Resident;
Resident* create(Shape grid,const int* flag,const float* volume,Layout layout,
                 int step,const void* image,std::size_t bytes,Info& info);
void release(Resident* run) noexcept;
const Ledger& ledger(const Resident& run) noexcept;
int committed(const Resident& run) noexcept;

// Allocate a caller-partitioned device arena during setup. Its lifetime
// ends with the run. Borrowed host data is released before return.
void* reserve(Resident& run,std::size_t bytes);
bool initialize(Resident& run,void* arena,const void* src,std::size_t bytes);
bool read_scalars(Resident& run,void* dst,const void* src,std::size_t bytes);
bool copy_fields(Resident& run,void* dst,const void* src,std::size_t bytes);
bool inspect(Resident& run,void* dst,const void* src,std::size_t bytes);
bool enable_timing(Resident& run,int sweeps);
bool mark(Resident& run,Stage stage);
bool elapsed(Resident& run,Times& times);
bool begin_step(Resident& run);
bool seal(Resident& run);  // record last write on the block stream
bool check(Resident& run); // synchronize that event for a collective decision
bool commit(Resident& run);
bool discard(Resident& run);
bool snapshot(Resident& run,void* image,std::size_t bytes);

// A fixed matrix may be supplied before a replay. Production assembly
// writes directly into the borrowed workspace. Each solve receives its
// current full-plane state, or a prepared compact x when gather is false.
bool load_system(Resident& run,int count,const PdfRow* rows,const float* extra);
bool transport(Resident& run,const Batch& batch,int first,bool gather=true);
bool collect(Resident& run,Result& out);
bool project(Resident& run,float dt);
}  // namespace hundun::detail::device
