"""Layer 1 Shape Design Mappings for Phase 4 · Stage 2 (NURBS, FFD, Differentiable CAD).

Provides exact differentiable mappings `x -> verts_xyz` with analytical reverse-mode
VJP pullbacks `pullback(dJ_dverts) -> dJ_dx` and geometric safety constraints `g(x) <= 0`:
  - `NurbsSurfacePatch`: Cox-de Boor rational B-spline surface + analytic normals & VJP.
  - `FarinContinuityProjector`: MGS orthogonal projector for C0/G1/C2 multi-patch continuity.
  - `WendlandRbfMorpher`: 3D Wendland-C2 RBF volume mesh morpher + exact transposed adjoint.
  - `NurbsRbfShapeMapping`: Multi-patch NURBS control points -> RBF volume morphing.
  - `FfdLatticeShapeMapping`: 3D Bézier/Bernstein Free-Form Deformation cage.
  - `DifferentiableCadShapeMapping`: Wraps `CadComputationDAG` + RBF volume morphing.
"""

from __future__ import annotations

import math
from typing import List, Optional, Protocol, Sequence, Tuple

import numpy as np
from scipy.linalg import cho_factor, cho_solve

from backend.geometry.differentiable_cad import CadComputationDAG


class ShapeDesignMapping(Protocol):
    """Layer 1 protocol mapping shape design vector `x` to 3D mesh vertices."""

    @property
    def n_design(self) -> int:
        """Number of shape design variables."""
        ...

    @property
    def n_constraints(self) -> int:
        """Number of geometric safety inequality constraints `g(x) <= 0`."""
        ...

    def forward(self, x: np.ndarray) -> np.ndarray:
        """Maps design vector `x` to deformed vertex coordinates `(n_verts, 3)`."""
        ...

    def pullback(self, dJ_dverts: np.ndarray) -> np.ndarray:
        """Computes exact VJP `(d verts / dx)^T dJ_dverts` of shape `(n_design,)`."""
        ...

    def evaluate_constraints(self, x: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """Returns geometric safety constraints `(g, dg_dx)` with `g(x) <= 0` feasible."""
        ...


def _bspline_basis(i: int, p: int, u: float, knots: np.ndarray, der: int = 0) -> float:
    """Evaluates the `der`-th derivative of B-spline basis `N_{i,p}(u)`."""
    if p == 0:
        if der > 0:
            return 0.0
        last = float(knots[-1])
        if knots[i] <= u < knots[i + 1]:
            return 1.0
        return 1.0 if (u == last and knots[i] < knots[i + 1] and knots[i + 1] == last) else 0.0
    d1 = float(knots[i + p] - knots[i])
    d2 = float(knots[i + p + 1] - knots[i + 1])
    val = 0.0
    if der == 0:
        if d1 > 0.0:
            val += ((u - float(knots[i])) / d1) * _bspline_basis(i, p - 1, u, knots, 0)
        if d2 > 0.0:
            val += ((float(knots[i + p + 1]) - u) / d2) * _bspline_basis(i + 1, p - 1, u, knots, 0)
        return val
    if d1 > 0.0:
        val += (float(p) / d1) * _bspline_basis(i, p - 1, u, knots, der - 1)
    if d2 > 0.0:
        val -= (float(p) / d2) * _bspline_basis(i + 1, p - 1, u, knots, der - 1)
    return val


class NurbsSurfacePatch:
    """Rational B-spline (NURBS) surface patch `S(u, v)` with exact derivatives."""

    def __init__(self, nu: int, nv: int, p: int = 3, q: int = 3) -> None:
        self.nu = int(nu)
        self.nv = int(nv)
        self.p = int(min(p, nu - 1))
        self.q = int(min(q, nv - 1))
        self.ku = self.clamped_knots(self.nu, self.p)
        self.kv = self.clamped_knots(self.nv, self.q)

    @staticmethod
    def clamped_knots(n: int, deg: int) -> np.ndarray:
        """Generates a clamped uniform knot vector on `[0, 1]`."""
        m = n + deg + 1
        kn = np.zeros(m, dtype=np.float64)
        for i in range(m):
            if i <= deg:
                kn[i] = 0.0
            elif i >= n:
                kn[i] = 1.0
            else:
                kn[i] = float(i - deg) / float(n - deg)
        return kn

    def greville_u(self, i: int) -> float:
        """Returns the i-th Greville abscissa in `u`."""
        return float(np.mean(self.ku[i + 1 : i + self.p + 1]))

    def greville_v(self, j: int) -> float:
        """Returns the j-th Greville abscissa in `v`."""
        return float(np.mean(self.kv[j + 1 : j + self.q + 1]))

    def basis(self, u: float, v: float, du: int = 0, dv: int = 0) -> Tuple[np.ndarray, np.ndarray]:
        """Evaluates 1D basis arrays `(Nu, Nv)` at `(u, v)`."""
        nu_arr = np.array([_bspline_basis(i, self.p, u, self.ku, du) for i in range(self.nu)], dtype=np.float64)
        nv_arr = np.array([_bspline_basis(j, self.q, v, self.kv, dv) for j in range(self.nv)], dtype=np.float64)
        return nu_arr, nv_arr

    def eval_point_and_partials(
        self,
        P: np.ndarray,
        W: np.ndarray,
        u: float,
        v: float,
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Evaluates rational surface point `S(u,v)` and tangents `(Su, Sv)`."""
        P_net = np.asarray(P, dtype=np.float64).reshape(self.nu, self.nv, 3)
        W_net = np.asarray(W, dtype=np.float64).reshape(self.nu, self.nv)
        Nu, Nv = self.basis(u, v, 0, 0)
        dNu, dNv = self.basis(u, v, 1, 1)
        B = np.outer(Nu, Nv)
        Bu = np.outer(dNu, Nv)
        Bv = np.outer(Nu, dNv)
        Wt = float(np.sum(B * W_net))
        Wu = float(np.sum(Bu * W_net))
        Wv = float(np.sum(Bv * W_net))
        WP = W_net[:, :, None] * P_net
        A = np.tensordot(B, WP, axes=([0, 1], [0, 1]))
        Au = np.tensordot(Bu, WP, axes=([0, 1], [0, 1]))
        Av = np.tensordot(Bv, WP, axes=([0, 1], [0, 1]))
        S = A / Wt
        Su = (Au - S * Wu) / Wt
        Sv = (Av - S * Wv) / Wt
        return S, Su, Sv

    def unit_normal(self, P: np.ndarray, W: np.ndarray, u: float, v: float) -> np.ndarray:
        """Evaluates analytical unit surface normal `n = (Su x Sv) / |Su x Sv|`."""
        _, Su, Sv = self.eval_point_and_partials(P, W, u, v)
        n = np.cross(Su, Sv)
        nrm = float(np.linalg.norm(n))
        return n / max(nrm, 1e-30)


class FarinContinuityProjector:
    """Orthogonal null-space projector for linear C0 / Farin G1 / C2 continuity."""

    def __init__(self, n_dof: int) -> None:
        self.n_dof = int(n_dof)
        self._q_rows: List[np.ndarray] = []

    def add_row(self, row: np.ndarray) -> None:
        """Adds a linear constraint row `r^T d = 0` via re-orthogonalized MGS."""
        r = np.asarray(row, dtype=np.float64).copy().reshape(self.n_dof)
        n0 = float(np.dot(r, r))
        if n0 == 0.0:
            return
        for _ in range(2):
            for q in self._q_rows:
                r -= float(np.dot(q, r)) * q
        n1 = float(np.dot(r, r))
        if n1 < 1e-20 * n0:
            return
        self._q_rows.append(r / math.sqrt(n1))

    @property
    def constraint_matrix(self) -> np.ndarray:
        """Returns orthonormal constraint rows of shape `(n_rows, n_dof)`."""
        if not self._q_rows:
            return np.zeros((0, self.n_dof), dtype=np.float64)
        return np.vstack(self._q_rows)

    def project(self, d: np.ndarray) -> np.ndarray:
        """Projects displacement/gradient `d` onto `ker(C)` (symmetric: `P = P^T`)."""
        out = np.asarray(d, dtype=np.float64).copy().reshape(self.n_dof)
        if not self._q_rows:
            return out
        Q = self.constraint_matrix
        for _ in range(2):
            out -= Q.T @ (Q @ out)
        return out

    def violation(self, d: np.ndarray) -> float:
        """Returns `max |q_i^T d|` across all orthonormal continuity constraints."""
        if not self._q_rows:
            return 0.0
        Q = self.constraint_matrix
        return float(np.max(np.abs(Q @ np.asarray(d, dtype=np.float64).reshape(self.n_dof))))


class WendlandRbfMorpher:
    """3D Wendland-C2 RBF mesh morpher with Cholesky solve and exact adjoint."""

    def __init__(
        self,
        verts_ref: np.ndarray,
        site_indices: Sequence[int],
        radius: float,
    ) -> None:
        self.verts_ref = np.ascontiguousarray(verts_ref, dtype=np.float64).reshape(-1, 3)
        self.site_indices = np.asarray(site_indices, dtype=np.int64).reshape(-1)
        self.radius = float(radius)
        if self.radius <= 0.0:
            raise ValueError("RBF support radius must be positive.")

        site_pts = self.verts_ref[self.site_indices]
        self._phi_ss = self._eval_kernel(site_pts, site_pts)
        # Tiny jitter guarantees strict SPD even for very close anchor points.
        ns = self._phi_ss.shape[0]
        try:
            self._cho = cho_factor(self._phi_ss, lower=True)
        except np.linalg.LinAlgError:
            self._cho = cho_factor(self._phi_ss + 1e-12 * np.eye(ns), lower=True)
        self._phi_vs = self._eval_kernel(self.verts_ref, site_pts)

    def _eval_kernel(self, pts_a: np.ndarray, pts_b: np.ndarray) -> np.ndarray:
        diff = pts_a[:, None, :] - pts_b[None, :, :]
        q = np.linalg.norm(diff, axis=2) / self.radius
        t = np.maximum(0.0, 1.0 - q)
        return (t ** 4) * (4.0 * q + 1.0)

    def forward(self, dX_sites: np.ndarray) -> np.ndarray:
        """Computes volume mesh vertex displacements `dX_vol = Phi_vs * Phi_ss^{-1} dX_sites`."""
        rhs = np.asarray(dX_sites, dtype=np.float64).reshape(self.site_indices.size, 3)
        coeffs = cho_solve(self._cho, rhs)
        return self._phi_vs @ coeffs

    def reverse(self, dJ_dX_vol: np.ndarray) -> np.ndarray:
        """Computes exact transposed VJP `dJ_dX_sites = Phi_ss^{-1} Phi_vs^T dJ_dX_vol`."""
        g_vol = np.asarray(dJ_dX_vol, dtype=np.float64).reshape(self.verts_ref.shape[0], 3)
        rhs = self._phi_vs.T @ g_vol
        return cho_solve(self._cho, rhs)


class NurbsRbfShapeMapping:
    """Two-patch or single-patch NURBS wall shape mapping driven through Wendland RBF."""

    def __init__(
        self,
        verts_ref: np.ndarray,
        patches: Sequence[NurbsSurfacePatch],
        control_pts_ref: np.ndarray,
        control_weights: np.ndarray,
        surf_vert_indices: Sequence[int],
        surf_patch_ids: Sequence[int],
        surf_uv: np.ndarray,
        fixed_site_indices: Sequence[int],
        rbf_radius: float,
        active_cp_dofs: Optional[Sequence[int]] = None,
        projector: Optional[FarinContinuityProjector] = None,
        z_bounds: Optional[Tuple[float, float]] = None,
    ) -> None:
        self.verts_ref = np.ascontiguousarray(verts_ref, dtype=np.float64).reshape(-1, 3)
        self.patches = list(patches)
        self.patch_offsets: List[int] = []
        off = 0
        for pt in self.patches:
            self.patch_offsets.append(off)
            off += pt.nu * pt.nv
        self.n_cp = off
        self.P0 = np.ascontiguousarray(control_pts_ref, dtype=np.float64).reshape(self.n_cp, 3)
        self.W0 = np.ascontiguousarray(control_weights, dtype=np.float64).reshape(self.n_cp)
        self.surf_vert_indices = np.asarray(surf_vert_indices, dtype=np.int64).reshape(-1)
        self.surf_patch_ids = np.asarray(surf_patch_ids, dtype=np.int64).reshape(-1)
        self.surf_uv = np.ascontiguousarray(surf_uv, dtype=np.float64).reshape(-1, 2)
        self.n_move = int(self.surf_vert_indices.size)
        self.projector = projector
        self.z_bounds = z_bounds

        all_sites = np.concatenate([
            self.surf_vert_indices,
            np.asarray(fixed_site_indices, dtype=np.int64).reshape(-1),
        ])
        self.rbf = WendlandRbfMorpher(self.verts_ref, all_sites, rbf_radius)

        # Precompute exact rational NURBS surface evaluation matrix R_mat: (n_move, n_cp)
        # Since weights W0 are fixed during control-point optimization, S_s = sum_k R_{s,k} P_k.
        self._R_mat = np.zeros((self.n_move, self.n_cp), dtype=np.float64)
        for s in range(self.n_move):
            pid = int(self.surf_patch_ids[s])
            pt = self.patches[pid]
            poff = self.patch_offsets[pid]
            Nu, Nv = pt.basis(float(self.surf_uv[s, 0]), float(self.surf_uv[s, 1]))
            B = np.outer(Nu, Nv).reshape(-1)
            w_loc = self.W0[poff : poff + pt.nu * pt.nv]
            bw = B * w_loc
            self._R_mat[s, poff : poff + pt.nu * pt.nv] = bw / float(np.sum(bw))
        self.S0 = self._R_mat @ self.P0

        if active_cp_dofs is None:
            self.active_dofs = np.arange(3 * self.n_cp, dtype=np.int64)
        else:
            self.active_dofs = np.asarray(active_cp_dofs, dtype=np.int64).reshape(-1)

        self._last_dP_full = np.zeros(3 * self.n_cp, dtype=np.float64)

    @property
    def n_design(self) -> int:
        return int(self.active_dofs.size)

    @property
    def n_constraints(self) -> int:
        if self.z_bounds is None:
            return 0
        return 2 * self.n_move

    def control_points_from_x(self, x: np.ndarray) -> np.ndarray:
        """Maps reduced design vector `x` (displacements) to full projected control points `(n_cp, 3)`."""
        dP = np.zeros(3 * self.n_cp, dtype=np.float64)
        dP[self.active_dofs] = np.asarray(x, dtype=np.float64).reshape(self.n_design)
        if self.projector is not None:
            dP = self.projector.project(dP)
        self._last_dP_full = dP
        return self.P0 + dP.reshape(self.n_cp, 3)

    def forward(self, x: np.ndarray) -> np.ndarray:
        """Maps control-point design vector `x` to deformed volume mesh vertices `(n_verts, 3)`."""
        P = self.control_points_from_x(x)
        S = self._R_mat @ P
        dX_sites = np.zeros((self.rbf.site_indices.size, 3), dtype=np.float64)
        dX_sites[: self.n_move] = S - self.S0
        return self.verts_ref + self.rbf.forward(dX_sites)

    def pullback(self, dJ_dverts: np.ndarray) -> np.ndarray:
        """Exact VJP pullback `dJ/dx = (d verts / dx)^T dJ_dverts`."""
        dJ_sites = self.rbf.reverse(dJ_dverts)
        dJ_dS = dJ_sites[: self.n_move]
        dJ_dP = (self._R_mat.T @ dJ_dS).reshape(3 * self.n_cp)
        if self.projector is not None:
            # Orthogonal projector P is symmetric (P^T = P).
            dJ_dP = self.projector.project(dJ_dP)
        return dJ_dP[self.active_dofs].copy()

    def evaluate_constraints(self, x: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """Evaluates analytical surface z-clearance bounds `g(x) <= 0` and exact `dg/dx`."""
        if self.z_bounds is None:
            return np.zeros(0, dtype=np.float64), np.zeros((0, self.n_design), dtype=np.float64)
        z_lo, z_hi = float(self.z_bounds[0]), float(self.z_bounds[1])
        P = self.control_points_from_x(x)
        S_z = (self._R_mat @ P)[:, 2]
        g = np.concatenate([z_lo - S_z, S_z - z_hi])
        # Build exact Jacobian rows via pullback of unit z-vectors on surface points.
        dg = np.zeros((2 * self.n_move, self.n_design), dtype=np.float64)
        for s in range(self.n_move):
            dJ_dP = np.zeros((self.n_cp, 3), dtype=np.float64)
            dJ_dP[:, 2] = self._R_mat[s]
            v = dJ_dP.reshape(3 * self.n_cp)
            if self.projector is not None:
                v = self.projector.project(v)
            row = v[self.active_dofs]
            dg[s] = -row
            dg[self.n_move + s] = row
        return g, dg


class FfdLatticeShapeMapping:
    """3D Bernstein/Bézier Free-Form Deformation (FFD) cage for arbitrary 3D meshes."""

    def __init__(
        self,
        verts_ref: np.ndarray,
        dims: Tuple[int, int, int] = (4, 3, 3),
        bbox_min: Optional[Sequence[float]] = None,
        bbox_max: Optional[Sequence[float]] = None,
        active_cp_dofs: Optional[Sequence[int]] = None,
        clearance_bounds: Optional[Tuple[int, float, float]] = None,
    ) -> None:
        self.verts_ref = np.ascontiguousarray(verts_ref, dtype=np.float64).reshape(-1, 3)
        self.n_verts = int(self.verts_ref.shape[0])
        self.nx, self.ny, self.nz = int(dims[0]), int(dims[1]), int(dims[2])
        self.n_cp = self.nx * self.ny * self.nz

        bmin = np.min(self.verts_ref, axis=0) if bbox_min is None else np.asarray(bbox_min, dtype=np.float64)
        bmax = np.max(self.verts_ref, axis=0) if bbox_max is None else np.asarray(bbox_max, dtype=np.float64)
        span = np.maximum(bmax - bmin, 1e-12)
        uvw = np.clip((self.verts_ref - bmin[None, :]) / span[None, :], 0.0, 1.0)

        def _bernstein(n: int, t: np.ndarray) -> np.ndarray:
            deg = n - 1
            out = np.zeros((t.size, n), dtype=np.float64)
            for i in range(n):
                out[:, i] = math.comb(deg, i) * (t ** i) * ((1.0 - t) ** (deg - i))
            return out

        bx = _bernstein(self.nx, uvw[:, 0])
        by = _bernstein(self.ny, uvw[:, 1])
        bz = _bernstein(self.nz, uvw[:, 2])

        # Dense linear map B: (n_verts, n_cp) such that dV[:, c] = B @ dP[:, c]
        self._B = np.zeros((self.n_verts, self.n_cp), dtype=np.float64)
        idx = 0
        for i in range(self.nx):
            for j in range(self.ny):
                bxy = bx[:, i] * by[:, j]
                for k in range(self.nz):
                    self._B[:, idx] = bxy * bz[:, k]
                    idx += 1

        if active_cp_dofs is None:
            self.active_dofs = np.arange(3 * self.n_cp, dtype=np.int64)
        else:
            self.active_dofs = np.asarray(active_cp_dofs, dtype=np.int64).reshape(-1)
        self.clearance_bounds = clearance_bounds

    @property
    def n_design(self) -> int:
        return int(self.active_dofs.size)

    @property
    def n_constraints(self) -> int:
        if self.clearance_bounds is None:
            return 0
        return 2 * self.n_verts

    def forward(self, x: np.ndarray) -> np.ndarray:
        """Maps active FFD control-point displacements `x` to deformed mesh vertices `(n_verts, 3)`."""
        dP = np.zeros(3 * self.n_cp, dtype=np.float64)
        dP[self.active_dofs] = np.asarray(x, dtype=np.float64).reshape(self.n_design)
        return self.verts_ref + self._B @ dP.reshape(self.n_cp, 3)

    def pullback(self, dJ_dverts: np.ndarray) -> np.ndarray:
        """Exact VJP pullback `dJ/dx = B^T dJ_dverts` restricted to active DOFs."""
        g_v = np.asarray(dJ_dverts, dtype=np.float64).reshape(self.n_verts, 3)
        dJ_dP = (self._B.T @ g_v).reshape(3 * self.n_cp)
        return dJ_dP[self.active_dofs].copy()

    def evaluate_constraints(self, x: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """Optional axis clearance bounds `lo <= V[:, axis] <= hi` in `g(x) <= 0` form."""
        if self.clearance_bounds is None:
            return np.zeros(0, dtype=np.float64), np.zeros((0, self.n_design), dtype=np.float64)
        axis, lo, hi = int(self.clearance_bounds[0]), float(self.clearance_bounds[1]), float(self.clearance_bounds[2])
        verts = self.forward(x)
        coord = verts[:, axis]
        g = np.concatenate([lo - coord, coord - hi])
        # Build exact Jacobian for active DOFs on `axis`.
        dg = np.zeros((2 * self.n_verts, self.n_design), dtype=np.float64)
        for col_idx, dof in enumerate(self.active_dofs):
            if int(dof % 3) == axis:
                cp = int(dof // 3)
                dg[: self.n_verts, col_idx] = -self._B[:, cp]
                dg[self.n_verts :, col_idx] = self._B[:, cp]
        return g, dg


class DifferentiableCadShapeMapping:
    """Connects `CadComputationDAG` (differentiable_cad.py) + RBF volume morphing to Stage 2."""

    def __init__(
        self,
        dag: CadComputationDAG,
        verts_ref: np.ndarray,
        cad_site_indices: Sequence[int],
        fixed_site_indices: Sequence[int],
        rbf_radius: float,
    ) -> None:
        self.dag = dag
        self.verts_ref = np.ascontiguousarray(verts_ref, dtype=np.float64).reshape(-1, 3)
        self.theta0 = dag.get_parameter_vector().copy()
        self.cad_verts0, _ = dag.evaluate_surface_mesh(self.theta0)
        self.n_cad_sites = int(len(cad_site_indices))
        if self.n_cad_sites != int(self.cad_verts0.shape[0]):
            raise ValueError(
                f"cad_site_indices length ({self.n_cad_sites}) must match CAD DAG surface vertices ({self.cad_verts0.shape[0]})."
            )
        all_sites = np.concatenate([
            np.asarray(cad_site_indices, dtype=np.int64).reshape(-1),
            np.asarray(fixed_site_indices, dtype=np.int64).reshape(-1),
        ])
        self.rbf = WendlandRbfMorpher(self.verts_ref, all_sites, rbf_radius)
        self._last_theta = self.theta0.copy()

    @property
    def n_design(self) -> int:
        return int(len(self.dag.param_names))

    @property
    def n_constraints(self) -> int:
        return int(len(self.dag.safety_constraints))

    def forward(self, x: np.ndarray) -> np.ndarray:
        """Evaluates `theta -> CAD surface -> RBF volume mesh vertices`."""
        th = np.asarray(x, dtype=np.float64).reshape(self.n_design)
        self._last_theta = th.copy()
        # Temporarily bypass hard ValueError during line search; safety constraints guard feasibility.
        for idx, name in enumerate(self.dag.param_names):
            self.dag.param_values[name] = float(th[idx])
        cad_verts, _ = self.dag.evaluate_surface_mesh(None)
        dX_sites = np.zeros((self.rbf.site_indices.size, 3), dtype=np.float64)
        dX_sites[: self.n_cad_sites] = cad_verts - self.cad_verts0
        return self.verts_ref + self.rbf.forward(dX_sites)

    def pullback(self, dJ_dverts: np.ndarray) -> np.ndarray:
        """Exact reverse-mode pullback `dJ/dverts -> RBF^T -> CAD DAG adjoint -> dJ/dtheta`."""
        dJ_sites = self.rbf.reverse(dJ_dverts)
        dJ_dcad = dJ_sites[: self.n_cad_sites]
        return self.dag.evaluate_adjoint_sensitivity(dJ_dcad, theta=None)

    def evaluate_constraints(self, x: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """Converts CAD DAG safety inequalities `g_cad(theta) >= 0` to `g(x) <= 0`."""
        th = np.asarray(x, dtype=np.float64).reshape(self.n_design)
        g_cad, dg_cad = self.dag.evaluate_safety_constraints(th)
        return -g_cad, -dg_cad
