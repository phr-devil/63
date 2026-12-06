"""
EM-T Stage 4B Subarray Lagrangian Weak Dual Decomposition Engine (EM-U7)
for 2D Lossy Planar Reflectarrays up to 32x32 = 1,024 elements (subarray_dual_decomp.py).

Theorem EM-U7 (Weak Dual Decomposition):
  Partition array elements {0..N-1} into G disjoint physical subarrays I_1, ..., I_G.
  For any consensus multipliers nu_1, ..., nu_G in R^M satisfying exact zero-sum:
      sum_{g=1}^G nu_g = 0,
  the global worst-case rotated lossy projection satisfies:
      max_{d in E, rho, z} sum_n w_n z_n  <=  sum_{g=1}^G max_{(d_g, z_g) in F_g} (w_g^T z_g + nu_g^T d_g).

Every subgradient iterate yields a provably valid global upper bound, and every accepted
certificate is independently audited in pure Python stdlib Fraction arithmetic by verify_em.py.
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass, field
from fractions import Fraction
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.optimize import linprog

from em_certifier import neumaier_shcherbina_bound, polygon_directions
from lossy_ellipsoid_hull import (
    PlanarReflectarray2DConfig,
    build_lossy_annular_hull_1d,
    compute_ellipsoid_phase_half_widths,
    evaluate_lossy_2d_af,
    lossy_interval_prescreen_bound,
    nominal_2d_phases,
    quantize_2d_phases_nearest,
)


@dataclass
class Planar2DWitness:
    u: float
    v: float
    d: Tuple[float, ...]
    rho_vec: List[float]
    af_real: float
    af_imag: float
    af_mag: float
    tau_eff: float
    margin_j: float


@dataclass
class DecomposedCertResult:
    name: str
    status: str  # "SEPARATED" | "COLLISION" | "UNRESOLVED"
    nx: int
    ny: int
    n_subarrays: int
    total_bits: int
    tau_discrete: float
    tau_eff: float
    ellipsoid_shrinkage_pct: float
    k_gon: int
    worst_j: float
    subarray_lp_calls: int
    skipped_dirs_prescreen: int
    subgrad_iters_total: int
    elapsed_sec: float
    phase_indices: Tuple[int, ...]
    witness: Optional[Planar2DWitness] = None
    angle_certificates: List[Dict[str, Any]] = field(default_factory=list)


def partition_2d_subarrays(nx: int, ny: int, block_x: int = 8, block_y: int = 8) -> List[List[int]]:
    """Partition an nx x ny row-major 2D array into disjoint block_x x block_y physical subarrays."""
    if nx % block_x != 0 or ny % block_y != 0:
        raise ValueError(f"Array {nx}x{ny} not evenly divisible by {block_x}x{block_y}")
    groups: List[List[int]] = []
    for gx in range(0, nx, block_x):
        for gy in range(0, ny, block_y):
            idxs = []
            for ix in range(gx, gx + block_x):
                for iy in range(gy, gy + block_y):
                    idxs.append(ix * ny + iy)
            groups.append(idxs)
    return groups


def _project_onto_ellipsoid_box(
    d: np.ndarray,
    mode_half_widths: Sequence[float],
    gamma_therm: float,
) -> np.ndarray:
    """Project modal vector d into intersection of box |d_m| <= Delta_d_m and ellipsoid sum (d_m/Delta_d_m)^2 <= gamma^2."""
    dd = np.array(mode_half_widths, dtype=np.float64)
    d_clip = np.clip(d, -dd, dd)
    norm2 = float(np.sum((d_clip / np.maximum(dd, 1e-12)) ** 2))
    if norm2 > gamma_therm**2:
        d_clip = d_clip * (gamma_therm / math.sqrt(norm2))
    return d_clip


def _probe_lossy_2d_witness(
    cfg: PlanarReflectarray2DConfig,
    psi: np.ndarray,
    u: float,
    v: float,
    d: Sequence[float],
) -> Optional[Planar2DWitness]:
    """
    Evaluate exact nonlinear lossy 2D AF at (u, v, d), choosing the worst-case lossy amplitude
    rho_n in {rho_lo, rho_hi} aligned with the nominal AF phase direction.
    """
    tau_eff = cfg.tau_eff
    # First evaluate at midpoint rho to get dominant complex phase angle
    af_mid = evaluate_lossy_2d_af(cfg, u, v, d, psi)
    angle_dom = math.atan2(af_mid.imag, af_mid.real)
    theta = nominal_2d_phases(cfg, u, v, psi)
    Phi = np.array(cfg.deformation_modes, dtype=np.float64)
    delta = np.array(d, dtype=np.float64) @ Phi if Phi.size > 0 else np.zeros(cfg.n_elements)
    proj = np.cos(theta + delta - angle_dom)
    rho_worst = np.where(proj >= 0.0, cfg.rho_hi, cfg.rho_lo)
    af = evaluate_lossy_2d_af(cfg, u, v, d, psi, rho_vec=rho_worst)
    mag = abs(af)
    if mag > tau_eff:
        return Planar2DWitness(
            u=float(u),
            v=float(v),
            d=tuple(float(x) for x in d),
            rho_vec=rho_worst.tolist(),
            af_real=float(af.real),
            af_imag=float(af.imag),
            af_mag=float(mag),
            tau_eff=float(tau_eff),
            margin_j=float(mag - tau_eff),
        )
    return None


def _build_subarray_lossy_lp(
    elem_indices: Sequence[int],
    theta_u: np.ndarray,
    h_ellip: np.ndarray,
    Phi: np.ndarray,
    mode_half_widths: Sequence[float],
    alpha_k: float,
    rho_lo: float,
    rho_hi: float,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, List[Dict[str, Any]]]:
    """
    Build the local (M + N_g)-variable LP relaxation A_g x_g <= b_g for subarray g
    using EM-T S4A lossy annular sector hull on each element i in elem_indices.
    """
    m_modes = len(mode_half_widths)
    n_g = len(elem_indices)
    n_vars = m_modes + n_g

    lb = np.empty(n_vars, dtype=np.float64)
    ub = np.empty(n_vars, dtype=np.float64)
    for m in range(m_modes):
        lb[m] = -float(mode_half_widths[m])
        ub[m] = float(mode_half_widths[m])
    lb[m_modes:] = -rho_hi
    ub[m_modes:] = rho_hi

    rows: List[np.ndarray] = []
    rhs: List[float] = []

    # 1. Explicit box constraints on local copy d_g (2M rows)
    for m in range(m_modes):
        r_hi = np.zeros(n_vars, dtype=np.float64)
        r_hi[m] = 1.0
        rows.append(r_hi)
        rhs.append(float(mode_half_widths[m]))

        r_lo = np.zeros(n_vars, dtype=np.float64)
        r_lo[m] = -1.0
        rows.append(r_lo)
        rhs.append(float(mode_half_widths[m]))

    # 2. Per-element lossy annular hull inequalities
    meta_g: List[Dict[str, Any]] = []
    for local_i, global_i in enumerate(elem_indices):
        z_col = m_modes + local_i
        psi_base = float(theta_u[global_i] - alpha_k)
        h_i = float(h_ellip[global_i])
        psi_lo = psi_base - h_i
        psi_hi = psi_base + h_i
        period_m, lossy_lines, region, c_min, c_max = build_lossy_annular_hull_1d(
            psi_lo, psi_hi, rho_lo, rho_hi
        )

        ln_meta = []
        for ln in lossy_lines:
            row = np.zeros(n_vars, dtype=np.float64)
            if ln.is_upper:
                row[z_col] = 1.0
                if m_modes > 0 and ln.k != 0.0:
                    row[:m_modes] = -ln.k * Phi[:, global_i]
                rows.append(row)
                rhs.append(ln.k * psi_base + ln.b)
            else:
                row[z_col] = -1.0
                if m_modes > 0 and ln.k != 0.0:
                    row[:m_modes] = ln.k * Phi[:, global_i]
                rows.append(row)
                rhs.append(-ln.k * psi_base - ln.b)
            ln_meta.append(
                {
                    "is_upper": ln.is_upper,
                    "kind": ln.kind,
                    "p_reduced": ln.p_reduced,
                }
            )
        meta_g.append(
            {
                "elem_idx": int(global_i),
                "period_m": int(period_m),
                "region": region,
                "lines": ln_meta,
            }
        )

    return np.vstack(rows), np.array(rhs, dtype=np.float64), lb, ub, meta_g


def certify_2d_planar_decomposed(
    cfg: PlanarReflectarray2DConfig,
    block_x: int = 8,
    block_y: int = 8,
    k_gon: int = 16,
    max_subgrad_iters: int = 6,
    dual_safety_margin: float = 1e-7,
) -> DecomposedCertResult:
    """
    Certify a 2D lossy planar reflectarray (e.g. 8x8 = 64 with G=1 or 32x32 = 1024 with G=16)
    under 4-mode thermoelastic strain-energy ellipsoid and EM-U7 subarray dual decomposition.
    """
    t0 = time.perf_counter()
    if cfg.phase_indices is not None:
        phase_indices = tuple(cfg.phase_indices)
        psi = np.array(
            [(int(idx) % (1 << b)) * (2.0 * math.pi / (1 << b)) for b, idx in zip(cfg.bit_allocation, phase_indices)],
            dtype=np.float64,
        )
    else:
        phase_indices, psi = quantize_2d_phases_nearest(cfg)

    Phi = np.array(cfg.deformation_modes, dtype=np.float64)
    m_modes = len(cfg.mode_half_widths)
    weights = np.array(cfg.weights, dtype=np.float64)
    h_ellip, _, shrink_pct = compute_ellipsoid_phase_half_widths(
        Phi, cfg.mode_half_widths, cfg.gamma_therm
    )

    subarrays = partition_2d_subarrays(cfg.nx, cfg.ny, block_x, block_y)
    n_groups = len(subarrays)
    tau_eff = cfg.tau_eff
    _, _, cos_pi_k = polygon_directions(k_gon)
    angles_k = 2.0 * math.pi * np.arange(k_gon, dtype=np.float64) / k_gon
    tau_poly = tau_eff * cos_pi_k

    # Phase 1: Fast exact nonlinear witness probe on ellipsoid center & extreme mode directions
    probe_ds: List[np.ndarray] = [np.zeros(m_modes, dtype=np.float64)]
    for m in range(m_modes):
        e_m = np.zeros(m_modes, dtype=np.float64)
        e_m[m] = cfg.mode_half_widths[m]
        probe_ds.append(_project_onto_ellipsoid_box(e_m, cfg.mode_half_widths, cfg.gamma_therm))
        probe_ds.append(_project_onto_ellipsoid_box(-e_m, cfg.mode_half_widths, cfg.gamma_therm))
    # Also probe balanced diagonal ellipsoid corners
    for sign_mask in (0, 1, 3, 5, 10, 15):
        d_diag = np.array(
            [cfg.mode_half_widths[m] * (1.0 if (sign_mask & (1 << m)) else -1.0) for m in range(m_modes)],
            dtype=np.float64,
        )
        probe_ds.append(_project_onto_ellipsoid_box(d_diag, cfg.mode_half_widths, cfg.gamma_therm))

    best_w: Optional[Planar2DWitness] = None
    for u, v in cfg.sidelobe_uv:
        for d_pt in probe_ds:
            w_cand = _probe_lossy_2d_witness(cfg, psi, u, v, d_pt)
            if w_cand is not None and (best_w is None or w_cand.margin_j > best_w.margin_j):
                best_w = w_cand

    if best_w is not None:
        return DecomposedCertResult(
            name=cfg.name,
            status="COLLISION",
            nx=cfg.nx,
            ny=cfg.ny,
            n_subarrays=n_groups,
            total_bits=int(sum(cfg.bit_allocation)),
            tau_discrete=cfg.tau_discrete,
            tau_eff=tau_eff,
            ellipsoid_shrinkage_pct=shrink_pct,
            k_gon=k_gon,
            worst_j=best_w.margin_j,
            subarray_lp_calls=0,
            skipped_dirs_prescreen=0,
            subgrad_iters_total=0,
            elapsed_sec=time.perf_counter() - t0,
            phase_indices=phase_indices,
            witness=best_w,
        )

    # Phase 2: EM-U7 Subarray Weak Dual Decomposition Certification
    lp_calls = 0
    skipped_dirs = 0
    subgrad_iters_total = 0
    worst_upper_over_cos = -float("inf")
    angle_certs: List[Dict[str, Any]] = []
    unresolved_count = 0

    for u, v in cfg.sidelobe_uv:
        theta_u = nominal_2d_phases(cfg, u, v, psi)
        dir_certs: List[Dict[str, Any]] = []

        for k in range(k_gon):
            alpha_k = float(angles_k[k])
            iv_bound = lossy_interval_prescreen_bound(
                theta_u, h_ellip, weights, alpha_k, cfg.rho_lo, cfg.rho_hi
            )
            if iv_bound <= tau_poly - dual_safety_margin:
                skipped_dirs += 1
                dir_certs.append({"k": k, "mode": "interval"})
                eff_mag = iv_bound / cos_pi_k
                if eff_mag > worst_upper_over_cos:
                    worst_upper_over_cos = eff_mag
                continue

            # Build G decoupled subarray LPs once for this (u, v, k)
            sub_lps = [
                _build_subarray_lossy_lp(
                    subarrays[g],
                    theta_u,
                    h_ellip,
                    Phi,
                    cfg.mode_half_widths,
                    alpha_k,
                    cfg.rho_lo,
                    cfg.rho_hi,
                )
                for g in range(n_groups)
            ]

            # Subgradient coordination of zero-sum consensus multipliers nu_g (sum_g nu_g = 0)
            nu = np.zeros((n_groups, m_modes), dtype=np.float64)
            best_global_ub = float("inf")
            best_nu: Optional[np.ndarray] = None
            best_duals: Optional[List[List[float]]] = None

            n_iters_here = 1 if n_groups == 1 else max_subgrad_iters
            for sg_it in range(n_iters_here):
                subgrad_iters_total += 1
                # Enforce exact zero-sum before solving
                if n_groups > 1:
                    nu -= np.mean(nu, axis=0, keepdims=True)
                    nu[-1] = -np.sum(nu[:-1], axis=0)

                total_ub = 0.0
                d_sols = np.zeros((n_groups, m_modes), dtype=np.float64)
                duals_g: List[List[float]] = []

                for g in range(n_groups):
                    A_g, b_g, lb_g, ub_g, _ = sub_lps[g]
                    n_g = len(subarrays[g])
                    q_g = np.zeros(m_modes + n_g, dtype=np.float64)
                    q_g[:m_modes] = nu[g]
                    q_g[m_modes:] = weights[subarrays[g]]

                    lp_calls += 1
                    res = linprog(
                        c=-q_g,
                        A_ub=A_g,
                        b_ub=b_g,
                        bounds=list(zip(lb_g.tolist(), ub_g.tolist())),
                        method="highs",
                    )
                    if res.success and res.ineqlin is not None and res.ineqlin.marginals is not None:
                        lam_g = np.maximum(0.0, -np.asarray(res.ineqlin.marginals, dtype=np.float64))
                        u_g = neumaier_shcherbina_bound(A_g, b_g, lb_g, ub_g, q_g, lam_g)
                        if res.x is not None:
                            d_sols[g] = res.x[:m_modes]
                    else:
                        lam_g = np.zeros(A_g.shape[0], dtype=np.float64)
                        u_g = neumaier_shcherbina_bound(A_g, b_g, lb_g, ub_g, q_g, lam_g)
                    total_ub += u_g
                    duals_g.append(lam_g.tolist())

                if total_ub < best_global_ub:
                    best_global_ub = total_ub
                    best_nu = nu.copy()
                    best_duals = duals_g

                if best_global_ub <= tau_poly - dual_safety_margin:
                    break

                # Probe consensus deformation in exact nonlinear lossy model
                d_bar = _project_onto_ellipsoid_box(
                    np.mean(d_sols, axis=0), cfg.mode_half_widths, cfg.gamma_therm
                )
                w_cand = _probe_lossy_2d_witness(cfg, psi, u, v, d_bar)
                if w_cand is not None:
                    return DecomposedCertResult(
                        name=cfg.name,
                        status="COLLISION",
                        nx=cfg.nx,
                        ny=cfg.ny,
                        n_subarrays=n_groups,
                        total_bits=int(sum(cfg.bit_allocation)),
                        tau_discrete=cfg.tau_discrete,
                        tau_eff=tau_eff,
                        ellipsoid_shrinkage_pct=shrink_pct,
                        k_gon=k_gon,
                        worst_j=w_cand.margin_j,
                        subarray_lp_calls=lp_calls,
                        skipped_dirs_prescreen=skipped_dirs,
                        subgrad_iters_total=subgrad_iters_total,
                        elapsed_sec=time.perf_counter() - t0,
                        phase_indices=phase_indices,
                        witness=w_cand,
                    )

                # Subgradient step on consensus multipliers
                if n_groups > 1:
                    d_mean = np.mean(d_sols, axis=0, keepdims=True)
                    grad = d_sols - d_mean
                    g_norm2 = float(np.sum(grad**2))
                    if g_norm2 < 1e-12:
                        break
                    step = 0.05 / ((sg_it + 1) * math.sqrt(g_norm2))
                    nu = nu - step * grad

            eff_mag = best_global_ub / cos_pi_k
            if eff_mag > worst_upper_over_cos:
                worst_upper_over_cos = eff_mag

            if best_global_ub <= tau_poly - dual_safety_margin and best_nu is not None and best_duals is not None:
                # Convert nu to exact zero-sum rational strings (nu[-1] = -sum(nu[:-1]))
                nu_q_rows = [
                    [Fraction(float(x)).limit_denominator(10**9) for x in best_nu[g]]
                    for g in range(n_groups - 1)
                ]
                last_nu = [
                    -sum((nu_q_rows[g][m] for g in range(n_groups - 1)), Fraction(0))
                    for m in range(m_modes)
                ]
                nu_q_rows.append(last_nu)

                dir_certs.append(
                    {
                        "k": k,
                        "mode": "decomposed_lp",
                        "nu_zero_sum": [[str(x) for x in row] for row in nu_q_rows],
                        "subarray_duals": best_duals,
                        "subarray_hull_meta": [sub_lps[g][4] for g in range(n_groups)],
                        "upper_bound": float(best_global_ub),
                    }
                )
            else:
                unresolved_count += 1

        angle_certs.append({"u": float(u), "v": float(v), "directions": dir_certs})

    status = "SEPARATED" if unresolved_count == 0 else "UNRESOLVED"
    return DecomposedCertResult(
        name=cfg.name,
        status=status,
        nx=cfg.nx,
        ny=cfg.ny,
        n_subarrays=n_groups,
        total_bits=int(sum(cfg.bit_allocation)),
        tau_discrete=cfg.tau_discrete,
        tau_eff=tau_eff,
        ellipsoid_shrinkage_pct=shrink_pct,
        k_gon=k_gon,
        worst_j=float(worst_upper_over_cos - tau_eff),
        subarray_lp_calls=lp_calls,
        skipped_dirs_prescreen=skipped_dirs,
        subgrad_iters_total=subgrad_iters_total,
        elapsed_sec=time.perf_counter() - t0,
        phase_indices=phase_indices,
        angle_certificates=angle_certs if status == "SEPARATED" else [],
    )
