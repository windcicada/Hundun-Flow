// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn
#include "app_import_detail.hpp"
#include <mpi.h>
#include <iostream>
#include <string_view>

int main(int argc, char** argv) {
  if (MPI_Init(&argc,&argv)!=MPI_SUCCESS) return 2;
  int rank=0;
  MPI_Comm_rank(MPI_COMM_WORLD,&rank);
  int result=2;
  const bool rebuild = argc == 5 &&
      std::string_view(argv[4]) == "--rebuild-patch-flux";
  if (argc != 4 && !rebuild) {
    if (rank==0) std::cerr << "usage: v04_pdf_import CASE TRANSFER RESTART [--rebuild-patch-flux]\n";
  } else {
    result=hundun::v04::detail::import_pdf_transfer(argv[1], argv[2], argv[3], true, 0, false, rebuild);
  }
  MPI_Finalize();
  return result;
}
