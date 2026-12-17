// Standalone real-MPI C++20 verification driver for Distributed Multi-Node Morton Octree.
// Compile in WSL2 / Linux with:
//   mpicxx -O2 -std=c++20 -DCFD_ENABLE_MPI -Ibackend/solver/native/include \
//       backend/solver/native/tests/mpi_octree_driver.cpp -o /tmp/mpi_octree_driver
// Run with:
//   mpirun --allow-run-as-root --oversubscribe -np 4 /tmp/mpi_octree_driver 4 4 4 3

#include "distributed_octree_mpi.hpp"

#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <mpi.h>

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    const int32_t rx = (argc > 1) ? std::atoi(argv[1]) : 4;
    const int32_t ry = (argc > 2) ? std::atoi(argv[2]) : 4;
    const int32_t rz = (argc > 3) ? std::atoi(argv[3]) : 4;
    const int32_t max_level = (argc > 4) ? std::atoi(argv[4]) : 3;

    cfd_solver::mpi_hpc::MpiRealComm comm(MPI_COMM_WORLD);
    MPI_Barrier(MPI_COMM_WORLD);
    const auto t0 = std::chrono::steady_clock::now();
    const auto sum = cfd_solver::mpi_hpc::run_distributed_octree_real_mpi(comm, rx, ry, rz, max_level);
    MPI_Barrier(MPI_COMM_WORLD);
    const double ms = std::chrono::duration<double, std::milli>(
        std::chrono::steady_clock::now() - t0).count();

    if (comm.rank() == 0) {
        std::cout << std::fixed << std::setprecision(12)
                  << "MPI_OCTREE_JSON {"
                  << "\"n_ranks\":" << sum.n_ranks
                  << ",\"rx\":" << rx << ",\"ry\":" << ry << ",\"rz\":" << rz
                  << ",\"max_level\":" << max_level
                  << ",\"global_leaves\":" << sum.global_leaves
                  << ",\"global_faces\":" << sum.global_faces
                  << ",\"seg2_halo_faces\":" << sum.seg2_halo_faces
                  << ",\"seg3_halo_faces\":" << sum.seg3_halo_faces
                  << ",\"balance_violations\":" << sum.balance_violations
                  << ",\"balance_rounds\":" << sum.balance_rounds
                  << ",\"morton_hash\":" << sum.morton_hash
                  << ",\"flux_l2_norm\":" << sum.flux_l2_norm
                  << ",\"exscan_contiguous\":" << (sum.exscan_contiguous ? "true" : "false")
                  << ",\"elapsed_ms\":" << std::setprecision(3) << ms
                  << "}\n";
    }
    MPI_Finalize();
    return (sum.balance_violations == 0 && sum.exscan_contiguous) ? 0 : 1;
}
