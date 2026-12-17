"""Phase 5G tests for Distributed Multi-Node Morton Octree (`MPI_Exscan` + `MPI_Alltoallv`).

Verifies:
1. Exact global leaf count & bit-exact sorted Morton key parity across 1, 2, 4, 8 ranks.
2. Distributed 1-layer ghost exchange & iterative 2:1 balance (0 global violations).
3. Weighted Morton SFC splitter load balancing (`imbalance_after <= imbalance_before`).
4. Contiguous global cell IDs via `MPI_Exscan` and exact global unique face count parity.
5. `FvmMeshLayout` `Seg2`/`Seg3` halo face extraction + exact FVM scalar diffusion flux
   parity vs 1-rank reference (`< 1e-13`).
6. File size ratchet (`< 800` lines per modified/added file).
"""

from __future__ import annotations

from pathlib import Path
import pytest

from backend.solver.mpi_hpc import DistributedOctreeReport, verify_distributed_octree

ROOT = Path(__file__).resolve().parents[1]


def test_p5g_line_budget() -> None:
    """All distributed octree & MPI backend files stay under the 800-line ratchet."""
    for rel in (
        "backend/solver/native/include/mpi_comm_backend.hpp",
        "backend/solver/native/include/distributed_octree_morton.hpp",
        "backend/solver/native/include/distributed_octree_mpi.hpp",
        "backend/solver/native/include/cfd_solver_phase5e_abi.h",
        "backend/solver/native/src/mpi_hpc_layer.cpp",
        "backend/solver/native/tests/mpi_octree_driver.cpp",
        "backend/solver/mpi_hpc.py",
        "tests/test_phase5g_distributed_octree.py",
    ):
        p = ROOT / rel
        assert p.is_file(), f"Missing {p}"
        nlines = len(p.read_text(encoding="utf-8").splitlines())
        assert nlines < 800, f"{rel} exceeded 800 lines ({nlines})"


@pytest.mark.parametrize("n_ranks", [1, 2, 4, 8])
def test_p5g_distributed_octree_parity_across_ranks(n_ranks: int) -> None:
    """Exact Morton key, 2:1 balance, MPI_Exscan ID, face count, and FVM flux parity."""
    rep = verify_distributed_octree(rx=4, ry=4, rz=4, max_level=3, n_ranks=n_ranks)
    assert isinstance(rep, DistributedOctreeReport)
    assert rep.global_leaves_1r > 100
    assert rep.global_leaves_nr == rep.global_leaves_1r
    assert rep.morton_key_mismatches == 0
    assert rep.balance_violations == 0
    assert rep.balance_rounds >= 1
    assert rep.global_faces_nr == rep.global_faces_1r
    assert rep.exscan_id_contiguous is True
    assert rep.max_flux_diff_vs_1rank < 1e-13
    if n_ranks > 1:
        assert rep.seg2_halo_faces + rep.seg3_halo_faces > 0
        assert rep.imbalance_after <= rep.imbalance_before + 1e-9
        assert rep.imbalance_after < 1.15
        assert rep.collective_bytes > 0


def test_p5g_distributed_octree_deep_adaptive_4ranks() -> None:
    """Stress test with max_level=4 on 4 ranks (thousands of adaptive leaves + 2:1 ripples)."""
    rep = verify_distributed_octree(rx=3, ry=3, rz=3, max_level=4, n_ranks=4)
    assert rep.global_leaves_nr == rep.global_leaves_1r
    assert rep.global_leaves_nr > 1000
    assert rep.morton_key_mismatches == 0
    assert rep.balance_violations == 0
    assert rep.global_faces_nr == rep.global_faces_1r
    assert rep.seg2_halo_faces > 0 and rep.seg3_halo_faces > 0
    assert rep.exscan_id_contiguous is True
    assert rep.max_flux_diff_vs_1rank < 1e-13
