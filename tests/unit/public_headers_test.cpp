// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

#include "app.hpp"
#include "boundary.hpp"
#include "case.hpp"
#include "cantera.hpp"
#include "chemistry.hpp"
#include "combustion.hpp"
#include "execution.hpp"
#include "field.hpp"
#include "flow.hpp"
#include "ibm.hpp"
#include "initialization.hpp"
#include "io.hpp"
#include "linear.hpp"
#include "mesh.hpp"
#include "parallel.hpp"
#include "physics.hpp"
#include "product.hpp"
#include "spray.hpp"
#include "status.hpp"
#include "types.hpp"

#include <type_traits>

static_assert(
    std::is_nothrow_move_constructible<hundun::CompiledCasePlan>::value,
    "public product plan must remain cheaply movable");
static_assert(
    std::is_nothrow_move_constructible<hundun::ProductDriver>::value,
    "public driver must remain cheaply movable");

int main() { return 0; }
