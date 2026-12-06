"""
EM-DDCT (Deformation-Domain Certificate Transfer) prototype.

Certifies an entire continuous deformation parameter polytope P = prod_m [p_lo_m, p_hi_m]
(where each operating state p in P has local deformation box [p_m - rho_m, p_m + rho_m])
by exploiting the convex piecewise-linear structure of the LP dual upper bound
U(p) = max_{u,k} lambda_{u,k}^T b_u(p) in affine parameter space:
  - Solve LP ONCE per (u, k) on the enclosing macro-box relaxation at the sub-polytope center.
  - Evaluate the exact affine dual bound at all 2^M polytope vertices (zero additional LPs).
  - If all vertices satisfy U(v) <= tau_poly, the ENTIRE continuous sub-polytope is certified SEPARATED.
  - Compares LP call count and wall-clock time against a dense grid scan baseline.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from scipy.optimize import linprog

from em_certifier import (
    build_box_lp_relaxation,
    neumaier_shcherbina_bound,
    polygon_directions,
    solve_box_direction_lp,
)
from em_model import (
    ReflectarrayConfig,
    phases_from_indices,
    quantize_phases_nearest,
    sll_db_to_threshold,
)


@dataclass
class DDCTRegionCertificate:
    param_sub_box: Tuple[Tuple[float, float], ...]
    angle_certificates: List[Dict[str, Any]]
    max_vertex_bound: float
    vertices_checked: int


@dataclass
class DDCTResult:
    status: str  # "DDCT_SEPARATED" | "UNRESOLVED"
    param_region_box: Tuple[Tuple[float, float], ...]
    local_half_widths: Tuple[float, ...]
    k_gon: int
    tau: float
    certified_volume_ratio: float
    sub_regions_certified: int
    sub_regions_unresolved: int
    total_vertices_checked: int
    lp_calls: int
    elapsed_sec: float
    max_vertex_bound: float
    region_certificates: List[DDCTRegionCertificate] = field(default_factory=list)


@dataclass
class GridBaselineResult:
    grid_shape: Tuple[int, ...]
    total_grid_points: int
    points_certified: int
    lp_calls: int
    elapsed_sec: float


def _enumerate_vertices(box: Sequence[Tuple[float, float]]) -> List[Tuple[float, ...]]:
    m = len(box)
    verts: List[Tuple[float, ...]] = []
    for mask in range(1 << m):
        verts.append(tuple(box[j][1] if (mask & (1 << j)) else box[j][0] for j in range(m)))
    return verts


def certify_deformation_region_ddct(
    cfg: ReflectarrayConfig,
    param_region_box: Sequence[Tuple[float, float]],
    local_half_widths: Sequence[float],
    k_gon: int = 32,
    max_sub_regions: int = 32,
    dual_safety_margin: float = 1e-8,
) -> DDCTResult:
    """
    Certify an entire continuous deformation parameter region param_region_box via EM-DDCT.
    """
    t0 = time.perf_counter()
    if cfg.phase_indices is not None:
        psi = phases_from_indices(cfg.bit_allocation, cfg.phase_indices)
    else:
        _, psi = quantize_phases_nearest(cfg)

    tau = sll_db_to_threshold(cfg.sll_db_limit)
    cos_a, sin_a, cos_pi_k = polygon_directions(k_gon)
    tau_poly = tau * cos_pi_k
    weights = np.array(cfg.weights, dtype=np.float64)
    m_modes = len(param_region_box)
    n = cfg.n_elements
    rho = tuple(float(r) for r in local_half_widths)
    root_p_box = tuple((float(lo), float(hi)) for lo, hi in param_region_box)

    def box_vol(b: Sequence[Tuple[float, float]]) -> float:
        v = 1.0
        for lo, hi in b:
            v *= hi - lo
        return v

    root_vol = box_vol(root_p_box)
    queue: List[Tuple[Tuple[float, float], ...]] = [root_p_box]
    certified_regions: List[DDCTRegionCertificate] = []
    unresolved_regions: List[Tuple[Tuple[float, float], ...]] = []
    lp_calls = 0
    total_vertices = 0
    global_max_v_bound = -float("inf")

    while queue:
        if len(certified_regions) + len(unresolved_regions) + len(queue) > max_sub_regions and len(queue) > 1:
            # Allow current popped region to try; prevent runaway splitting
            pass
        p_box = queue.pop(0)
        macro_box = tuple((p_box[m][0] - rho[m], p_box[m][1] + rho[m]) for m in range(m_modes))
        p_center = tuple(0.5 * (p_box[m][0] + p_box[m][1]) for m in range(m_modes))
        vertices = _enumerate_vertices(p_box)

        region_ok = True
        region_max_ub = -float("inf")
        angle_certs: List[Dict[str, Any]] = []

        for u in cfg.sidelobe_angles_u:
            # Build macro-box relaxation ONCE (valid for every d in B(p) for all p in p_box)
            lp_macro = build_box_lp_relaxation(cfg, psi, u, macro_box)
            # Modify first 2M rows of b_ub to reflect center p_center for solving the anchor LP
            b_center = lp_macro.b_ub.copy()
            for m in range(m_modes):
                b_center[2 * m] = p_center[m] + rho[m]
                b_center[2 * m + 1] = -(p_center[m] - rho[m])

            duals_k: List[List[float]] = []
            bounds_macro = list(zip(lp_macro.lb.tolist(), lp_macro.ub.tolist()))

            for k in range(k_gon):
                lp_calls += 1
                q = np.zeros(m_modes + 2 * n, dtype=np.float64)
                q[m_modes : m_modes + n] = weights * float(cos_a[k])
                q[m_modes + n : m_modes + 2 * n] = weights * float(sin_a[k])

                res = linprog(
                    c=-q,
                    A_ub=lp_macro.A_ub,
                    b_ub=b_center,
                    bounds=bounds_macro,
                    method="highs",
                )
                if res.success and res.ineqlin is not None and res.ineqlin.marginals is not None:
                    lam = np.maximum(0.0, -np.asarray(res.ineqlin.marginals, dtype=np.float64))
                else:
                    lam = np.zeros(lp_macro.A_ub.shape[0], dtype=np.float64)

                duals_k.append(lam.tolist())

                # Evaluate affine dual bound at ALL 2^M vertices (ZERO extra LP calls!)
                r_vec = q - lp_macro.A_ub.T @ lam
                resid_macro = float(np.sum(np.maximum(r_vec * lp_macro.lb, r_vec * lp_macro.ub)))
                static_part = float(lam[2 * m_modes :] @ lp_macro.b_ub[2 * m_modes :])

                for v in vertices:
                    dyn_part = 0.0
                    for m in range(m_modes):
                        dyn_part += float(lam[2 * m]) * (v[m] + rho[m])
                        dyn_part += float(lam[2 * m + 1]) * (-(v[m] - rho[m]))
                    u_v = dyn_part + static_part + resid_macro
                    if u_v > region_max_ub:
                        region_max_ub = u_v
                    if u_v > tau_poly - dual_safety_margin:
                        region_ok = False
                        break
                if not region_ok:
                    break

            if not region_ok:
                break
            angle_certs.append({"u": float(u), "duals": duals_k})

        if region_ok:
            total_vertices += len(vertices)
            if region_max_ub > global_max_v_bound:
                global_max_v_bound = region_max_ub
            certified_regions.append(
                DDCTRegionCertificate(
                    param_sub_box=p_box,
                    angle_certificates=angle_certs,
                    max_vertex_bound=float(region_max_ub),
                    vertices_checked=len(vertices),
                )
            )
        else:
            if len(certified_regions) + len(unresolved_regions) + len(queue) + 2 <= max_sub_regions:
                widths = [hi - lo for lo, hi in p_box]
                split_dim = int(np.argmax(widths))
                mid = 0.5 * (p_box[split_dim][0] + p_box[split_dim][1])
                left = list(p_box)
                right = list(p_box)
                left[split_dim] = (p_box[split_dim][0], mid)
                right[split_dim] = (mid, p_box[split_dim][1])
                queue.append(tuple(left))
                queue.append(tuple(right))
            else:
                unresolved_regions.append(p_box)

    cert_vol = sum(box_vol(r.param_sub_box) for r in certified_regions)
    cov_ratio = cert_vol / root_vol if root_vol > 0 else 0.0
    status = "DDCT_SEPARATED" if len(unresolved_regions) == 0 else "UNRESOLVED"

    return DDCTResult(
        status=status,
        param_region_box=root_p_box,
        local_half_widths=rho,
        k_gon=k_gon,
        tau=tau,
        certified_volume_ratio=float(cov_ratio),
        sub_regions_certified=len(certified_regions),
        sub_regions_unresolved=len(unresolved_regions),
        total_vertices_checked=total_vertices,
        lp_calls=lp_calls,
        elapsed_sec=time.perf_counter() - t0,
        max_vertex_bound=float(global_max_v_bound),
        region_certificates=certified_regions if status == "DDCT_SEPARATED" else [],
    )


def dense_grid_scan_baseline(
    cfg: ReflectarrayConfig,
    param_region_box: Sequence[Tuple[float, float]],
    local_half_widths: Sequence[float],
    grid_per_dim: int = 11,
    k_gon: int = 32,
) -> GridBaselineResult:
    """
    Point-by-point dense grid scan baseline over param_region_box:
    at each grid point p, solves the K-gon LP relaxation on local box [p - rho, p + rho].
    """
    t0 = time.perf_counter()
    if cfg.phase_indices is not None:
        psi = phases_from_indices(cfg.bit_allocation, cfg.phase_indices)
    else:
        _, psi = quantize_phases_nearest(cfg)

    tau = sll_db_to_threshold(cfg.sll_db_limit)
    cos_a, sin_a, cos_pi_k = polygon_directions(k_gon)
    tau_poly = tau * cos_pi_k
    weights = np.array(cfg.weights, dtype=np.float64)
    m_modes = len(param_region_box)
    rho = tuple(float(r) for r in local_half_widths)

    axes = [np.linspace(lo, hi, grid_per_dim) for lo, hi in param_region_box]
    mesh = np.meshgrid(*axes, indexing="ij")
    pts = np.stack([g.ravel() for g in mesh], axis=-1)

    lp_calls = 0
    certified_pts = 0
    for pt in pts:
        local_box = tuple((float(pt[m] - rho[m]), float(pt[m] + rho[m])) for m in range(m_modes))
        pt_ok = True
        for u in cfg.sidelobe_angles_u:
            lp_data = build_box_lp_relaxation(cfg, psi, u, local_box)
            for k in range(k_gon):
                lp_calls += 1
                u_bound, _, _ = solve_box_direction_lp(
                    lp_data, weights, float(cos_a[k]), float(sin_a[k]), m_modes
                )
                if u_bound > tau_poly:
                    pt_ok = False
                    break
            if not pt_ok:
                break
        if pt_ok:
            certified_pts += 1

    return GridBaselineResult(
        grid_shape=(grid_per_dim,) * m_modes,
        total_grid_points=int(len(pts)),
        points_certified=certified_pts,
        lp_calls=lp_calls,
        elapsed_sec=time.perf_counter() - t0,
    )
