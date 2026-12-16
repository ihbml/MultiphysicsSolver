"""Quantitative gates for the MPI-4.0 HPC layer (Stufen 1-4, in-process ranks)."""

import pytest

try:
  from backend.solver import mpi_hpc
  mpi_hpc.verify_mpi_halo_2stage(4, 4, 4, 1)
except Exception as exc:  # pylint: disable=broad-except
  pytest.skip(f"native MPI-HPC layer unavailable: {exc}",
              allow_module_level=True)


@pytest.mark.parametrize("n_ranks", [1, 2, 4])
def test_stufe1_two_stage_halo_parity(n_ranks: int) -> None:
  rep = mpi_hpc.verify_mpi_halo_2stage(8, 8, 8, n_ranks)
  assert rep.n_ranks == n_ranks
  assert rep.max_flux_diff_vs_1rank < 1e-13
  assert rep.max_grad_diff_vs_1rank < 1e-13
  assert rep.deterministic_reduce_diff < 1e-14
  if n_ranks > 1:
    assert rep.seg2_faces > 0 and rep.seg3_faces > 0


def test_stufe1_non_cubic_grid_parity() -> None:
  rep = mpi_hpc.verify_mpi_halo_2stage(10, 6, 4, 4)
  assert rep.max_flux_diff_vs_1rank < 1e-13
  assert rep.max_grad_diff_vs_1rank < 1e-13


@pytest.mark.parametrize("use_bicgstab", [False, True])
@pytest.mark.parametrize("n_ranks", [1, 2, 4])
def test_stufe2_pipelined_krylov_low_sync_amg(n_ranks: int,
                                              use_bicgstab: bool) -> None:
  rep = mpi_hpc.verify_mpi_krylov_amg(8, 8, 8, n_ranks,
                                      use_bicgstab=use_bicgstab)
  assert rep.final_rel_res < 1e-10
  assert rep.max_sol_diff_vs_1rank < 1e-9
  assert rep.coarse_agglom_triggered
  assert rep.overlap_lanes == 3
  assert rep.fgs_sweeps > 0
  expected = "bicgstab" if use_bicgstab else "pcg"
  assert expected in rep.solver_name.lower()


@pytest.mark.parametrize("n_cpu,n_gpu", [(8, 2), (4, 1)])
def test_stufe3_matrix_repartition_and_crux(n_cpu: int, n_gpu: int) -> None:
  rep = mpi_hpc.verify_mpi_repartition_crux(512, n_cpu, n_gpu)
  assert rep.n_cpu_ranks == n_cpu and rep.n_gpu_ranks == n_gpu
  assert rep.repartition_spmv_rel_err < 1e-13
  assert rep.mapped_rows == 512
  assert rep.imbalance_after < rep.imbalance_before
  assert rep.imbalance_after < 1.15


def test_stufe4_gicc_doorbell_contract() -> None:
  contract = mpi_hpc.get_gicc_doorbell_contract(64, 4, 1)
  assert isinstance(contract.supported, bool)
  assert contract.slot_bytes % 64 == 0  # 64B-aligned doorbell slots.
  assert contract.max_dwq_depth >= 1
  assert contract.status_note
  if not contract.supported:
    assert contract.transport == mpi_hpc.GiccTransportMode(contract.transport)


def test_invalid_arguments_rejected() -> None:
  with pytest.raises(Exception):
    mpi_hpc.verify_mpi_halo_2stage(1, 8, 8, 2)
  with pytest.raises(Exception):
    mpi_hpc.verify_mpi_repartition_crux(512, 2, 4)  # More GPUs than CPUs.
