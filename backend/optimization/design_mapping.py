"""Layer 1 DesignMapping: FVM Helmholtz PDE filter + Wang-Guest Heaviside.

Implements exact volume-weighted FVM Helmholtz filtering and smooth Heaviside
projection with non-design masks (`0=design`, `1=frozen_fluid`, `2=frozen_solid`)
and exact transposed reverse-mode VJP pullback.
"""

from __future__ import annotations

from typing import Optional

import numpy as np

from backend.meshing.models import UnstructuredMesh
from backend.optimization.native_opt import (
    SolverOptHelmholtzConfigC,
    native_helmholtz_adjoint,
    native_helmholtz_forward,
)


class SimpHelmholtzMapping:
    """Volume-weighted FVM Helmholtz + Wang-Guest Heaviside design mapping.

    Attributes:
      mesh: Target unstructured polyhedral FVM mesh.
      r_filter: Helmholtz PDE filter length scale ``r`` [m] (set ``0.0`` to disable).
      beta: Smooth Heaviside sharpness parameter ``beta > 0``.
      eta: Heaviside threshold ``eta in (0, 1)`` (parameterizable for Stage 4B
        eroded/intermediate/dilated 3-field robust projection).
      use_heaviside: Enables Wang-Guest tanh Heaviside projection.
      non_design_mask: Optional int32 array of length ``n_cells`` where
        ``0 = design``, ``1 = frozen_fluid (gamma_bar=1)``,
        ``2 = frozen_solid (gamma_bar=0)``.
    """

    def __init__(
        self,
        mesh: UnstructuredMesh,
        *,
        r_filter: float = 0.05,
        beta: float = 1.0,
        eta: float = 0.5,
        use_heaviside: bool = True,
        non_design_mask: Optional[np.ndarray] = None,
        cg_tol: float = 1e-14,
        max_cg_iters: int = 2000,
    ) -> None:
        self.mesh = mesh
        self.r_filter = float(r_filter)
        self.beta = float(beta)
        self.eta = float(eta)
        self.use_heaviside = bool(use_heaviside)
        self.cg_tol = float(cg_tol)
        self.max_cg_iters = int(max_cg_iters)

        nc = int(mesh.num_cells)
        if non_design_mask is not None:
            mask = np.ascontiguousarray(non_design_mask, dtype=np.int32)
            if mask.shape != (nc,):
                raise ValueError(f"non_design_mask shape {mask.shape} != ({nc},)")
            self.non_design_mask: Optional[np.ndarray] = mask
        else:
            self.non_design_mask = None

        self._last_gamma_tilde: Optional[np.ndarray] = None
        self._last_gamma_bar: Optional[np.ndarray] = None

    @property
    def n_design(self) -> int:
        """Returns the number of cell-wise design variables."""
        return int(self.mesh.num_cells)

    @property
    def last_gamma_bar(self) -> Optional[np.ndarray]:
        """Returns the most recently evaluated projected physical density."""
        return self._last_gamma_bar

    def to_c_config(self) -> SolverOptHelmholtzConfigC:
        """Builds the 48-byte C-ABI `SolverOptHelmholtzConfigC` struct."""
        return SolverOptHelmholtzConfigC(
            max_cg_iters=int(self.max_cg_iters),
            use_heaviside=1 if self.use_heaviside else 0,
            r_filter=float(self.r_filter),
            beta=float(self.beta),
            eta=float(self.eta),
            cg_tol=float(self.cg_tol),
            pad0=0.0,
        )

    def set_continuation(self, beta: float, eta: float = 0.5) -> None:
        """Updates Heaviside sharpness ``beta`` and threshold ``eta``."""
        self.beta = float(beta)
        self.eta = float(eta)

    def forward(self, x: np.ndarray) -> np.ndarray:
        """Maps raw design variables ``x`` to physical density ``gamma_bar``.

        Args:
          x: Design vector of shape ``(n_cells,)``.

        Returns:
          Physical density ``gamma_bar`` of shape ``(n_cells,)`` in ``[0, 1]``.
        """
        gt, gb, _iters = native_helmholtz_forward(
            self.mesh,
            x,
            self.to_c_config(),
            non_design_mask=self.non_design_mask,
        )
        self._last_gamma_tilde = gt
        self._last_gamma_bar = gb
        return gb

    def pullback(self, v_gamma_bar: np.ndarray) -> np.ndarray:
        """Computes exact VJP ``(d gamma_bar / dx)^T v_gamma_bar``.

        Uses the cached ``gamma_tilde`` from the most recent `forward` call and
        solves ``(M + r^2 K^T) lambda = dJ/dgamma_tilde; dJ/dx = M * lambda``.

        Args:
          v_gamma_bar: Cotangent vector ``dJ/dgamma_bar`` of shape ``(n_cells,)``.

        Returns:
          Pulled-back gradient ``dJ/dx`` of shape ``(n_cells,)``.

        Raises:
          RuntimeError: If called before `forward`.
        """
        if self._last_gamma_tilde is None:
            raise RuntimeError("pullback() called before forward().")
        d_x, _iters = native_helmholtz_adjoint(
            self.mesh,
            self._last_gamma_tilde,
            v_gamma_bar,
            self.to_c_config(),
            non_design_mask=self.non_design_mask,
        )
        return d_x
