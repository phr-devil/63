"""
Patch-P0: Correlation-Preserving Joint Mainlobe-Sidelobe Certifier (joint_sll_certifier.py).

Certifies the exact joint inequality under a SHARED deformation vector d in E_ellip
and SHARED lossy amplitudes rho_n in [rho_lo, rho_hi]:

    J_joint(u_SL, alpha_k) = sup_{d in E, rho} [
        Re(e^{-j alpha_k} AF_0(u_SL; d, rho)) - rho_eff * Re(e^{-j phi_0} AF_0(u_0; d, rho))
    ] + Delta_joint <= 0

where:
  - rho_eff     = rho_SL * cos(pi / K)   (mandatory inscribed-circle contraction)
  - Delta_joint = (1 + rho_eff) * Delta_tau_couple + Delta_tau_cont  (bilateral MC + Peano)

Uses the exact per-element phasor combination identity:
    cos(theta_SL - alpha_k + delta_n) - rho_eff * cos(theta_0 - phi_0 + delta_n)
      == A_n * cos(gamma_n + delta_n)
preserving 100% correlation of both d and rho_n with ZERO extra LP variables, combined with
Patch-P0 inflection-split lossy annular hulls and EM-U7 G-subarray weak dual decomposition.
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass, field
from fractions import Fraction
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.optimize import linprog

from em_certifier import neumaier_shcherbina_bound
from em_model import inscribed_polygon_factor
from lossy_ellipsoid_hull import (
    PlanarReflectarray2DConfig,
    build_lossy_annular_hull_1d,
    compute_ellipsoid_phase_half_widths,
    evaluate_lossy_2d_af,
    lossy_interval_prescreen_bound,
    nominal_2d_phases,
    quantize_2d_phases_nearest,
)
from subarray_dual_decomp import partition_2d_subarrays


@dataclass
class JointSLLCertResult:
    name: str
    status: str  # "SEPARATED" | "COLLISION" | "UNRESOLVED"
    n_elements: int
    n_subarrays: int
    sll_db_target: float
    rho_sl: float
    rho_eff: float
    delta_joint: float
    phi0_ref: float
    k_gon: int
    worst_j_joint: float
    subarray_lp_calls: int
    skipped_dirs_prescreen: int
    elapsed_sec: float
    phase_indices: Tuple[int, ...]
    angle_certificates: List[Dict[str, Any]] = field(default_factory=list)


def _combine_joint_phasors(
    theta_sl: np.ndarray,
    theta_0: np.ndarray,
    alpha_k: float,
    phi0: float,
    rho_eff: float,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Exact phasor combination:
      cos(theta_sl - alpha_k + delta) - rho_eff * cos(theta_0 - phi0 + delta)
        = A * cos(gamma + delta)
    Returns (A, gamma).
    """
    a_sl = theta_sl - alpha_k
    a_0 = theta_0 - phi0
    x = np.cos(a_sl) - rho_eff * np.cos(a_0)
    y = np.sin(a_sl) - rho_eff * np.sin(a_0)
    amp = np.hypot(x, y)
    gamma = np.arctan2(y, x)
    return amp, gamma


def _build_joint_subarray_lp(
    elem_indices: Sequence[int],
    gamma_vec: np.ndarray,
    h_ellip: np.ndarray,
    Phi: np.ndarray,
    mode_half_widths: Sequence[float],
    rho_lo: float,
    rho_hi: float,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, List[Dict[str, Any]]]:
    """Build local (M + N_g)-var LP for subarray g using inflection-split lossy annular hull."""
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
    for m in range(m_modes):
        r_hi = np.zeros(n_vars, dtype=np.float64)
        r_hi[m] = 1.0
        rows.append(r_hi)
        rhs.append(float(mode_half_widths[m]))

        r_lo = np.zeros(n_vars, dtype=np.float64)
        r_lo[m] = -1.0
        rows.append(r_lo)
        rhs.append(float(mode_half_widths[m]))

    meta_g: List[Dict[str, Any]] = []
    for local_i, gi in enumerate(elem_indices):
        z_col = m_modes + local_i
        psi_base = float(gamma_vec[gi])
        h_i = float(h_ellip[gi])
        psi_lo = psi_base - h_i
        psi_hi = psi_base + h_i
        period_m, lossy_lines, region, _, _ = build_lossy_annular_hull_1d(
            psi_lo, psi_hi, rho_lo, rho_hi, inflection_split=True
        )
        ln_meta = []
        for ln in lossy_lines:
            row = np.zeros(n_vars, dtype=np.float64)
            if ln.is_upper:
                row[z_col] = 1.0
                if m_modes > 0 and ln.k != 0.0:
                    row[:m_modes] = -ln.k * Phi[:, gi]
                rows.append(row)
                rhs.append(ln.k * psi_base + ln.b)
            else:
                row[z_col] = -1.0
                if m_modes > 0 and ln.k != 0.0:
                    row[:m_modes] = ln.k * Phi[:, gi]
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
                "elem_idx": int(gi),
                "period_m": int(period_m),
                "region": region,
                "lines": ln_meta,
            }
        )
    return np.vstack(rows), np.array(rhs, dtype=np.float64), lb, ub, meta_g


def certify_joint_sll_2d(
    cfg: PlanarReflectarray2DConfig,
    sll_db_target: float,
    block_x: int = 8,
    block_y: int = 8,
    k_gon: int = 16,
    max_subgrad_iters: int = 6,
    dual_safety_margin: float = 1e-7,
    collect_certificates: bool = True,
) -> JointSLLCertResult:
    """
    Certify correlation-preserving joint SLL bound:
      |AF(u_SL)| / |AF(u_0)| <= 10^(sll_db_target / 20)
    simultaneously accounting for:
      - Polygon inscribed-circle contraction rho_eff = rho_SL * cos(pi / K)
      - Bilateral mutual coupling + continuous solid-angle Peano deduction:
          Delta_joint = (1 + rho_eff) * tau_mc_margin + tau_cont_margin
      - Inflection-split lossy annular hull & 4-mode thermoelastic ellipsoid
      - EM-U7 G-subarray weak dual decomposition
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
    h_ellip, _, _ = compute_ellipsoid_phase_half_widths(Phi, cfg.mode_half_widths, cfg.gamma_therm)

    subarrays = partition_2d_subarrays(cfg.nx, cfg.ny, block_x, block_y)
    n_groups = len(subarrays)

    rho_sl = 10.0 ** (sll_db_target / 20.0)
    cos_pi_k = inscribed_polygon_factor(k_gon)
    rho_eff = rho_sl * cos_pi_k
    delta_joint = (1.0 + rho_eff) * cfg.tau_mc_margin + cfg.tau_cont_margin

    # Nominal mainlobe phase reference phi0
    af0_nom = evaluate_lossy_2d_af(cfg, cfg.scan_u0, cfg.scan_v0, (0.0,) * m_modes, psi)
    phi0_ref = round(math.atan2(af0_nom.imag, af0_nom.real), 6)
    theta_0 = nominal_2d_phases(cfg, cfg.scan_u0, cfg.scan_v0, psi)

    angles_k = 2.0 * math.pi * np.arange(k_gon, dtype=np.float64) / k_gon
    lp_calls = 0
    skipped_dirs = 0
    worst_j_joint = -float("inf")
    unresolved_count = 0
    angle_certs: List[Dict[str, Any]] = []

    for u, v in cfg.sidelobe_uv:
        theta_sl = nominal_2d_phases(cfg, u, v, psi)
        dir_certs: List[Dict[str, Any]] = []

        for k in range(k_gon):
            alpha_k = float(angles_k[k])
            amp_n, gamma_n = _combine_joint_phasors(theta_sl, theta_0, alpha_k, phi0_ref, rho_eff)
            eff_weights = weights * amp_n

            # Fast lossless interval pre-screening on combined phasors
            iv_bound = lossy_interval_prescreen_bound(
                gamma_n, h_ellip, eff_weights, 0.0, cfg.rho_lo, cfg.rho_hi
            ) + delta_joint
            if iv_bound <= -dual_safety_margin:
                skipped_dirs += 1
                if iv_bound > worst_j_joint:
                    worst_j_joint = iv_bound
                if collect_certificates:
                    dir_certs.append({"k": k, "mode": "interval"})
                continue

            # Solve G decoupled subarray LPs via EM-U7 weak dual decomposition
            sub_lps = [
                _build_joint_subarray_lp(
                    subarrays[g], gamma_n, h_ellip, Phi, cfg.mode_half_widths, cfg.rho_lo, cfg.rho_hi
                )
                for g in range(n_groups)
            ]

            nu = np.zeros((n_groups, m_modes), dtype=np.float64)
            best_j = float("inf")
            best_nu: Optional[np.ndarray] = None
            best_duals: Optional[List[List[float]]] = None

            n_iters_here = 1 if n_groups == 1 else max_subgrad_iters
            for sg_it in range(n_iters_here):
                if n_groups > 1:
                    nu -= np.mean(nu, axis=0, keepdims=True)
                    nu[-1] = -np.sum(nu[:-1], axis=0)

                total_ub = delta_joint
                d_sols = np.zeros((n_groups, m_modes), dtype=np.float64)
                duals_g: List[List[float]] = []

                for g in range(n_groups):
                    A_g, b_g, lb_g, ub_g, _ = sub_lps[g]
                    n_g = len(subarrays[g])
                    q_g = np.zeros(m_modes + n_g, dtype=np.float64)
                    q_g[:m_modes] = nu[g]
                    q_g[m_modes:] = eff_weights[subarrays[g]]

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

                if total_ub < best_j:
                    best_j = total_ub
                    best_nu = nu.copy()
                    best_duals = duals_g

                if best_j <= -dual_safety_margin:
                    break

                if n_groups > 1:
                    grad = d_sols - np.mean(d_sols, axis=0, keepdims=True)
                    g_norm2 = float(np.sum(grad**2))
                    if g_norm2 < 1e-12:
                        break
                    step = 0.05 / ((sg_it + 1) * math.sqrt(g_norm2))
                    nu = nu - step * grad

            if best_j > worst_j_joint:
                worst_j_joint = best_j

            if best_j <= -dual_safety_margin and best_nu is not None and best_duals is not None:
                if collect_certificates:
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
                            "j_joint_upper": float(best_j),
                        }
                    )
            else:
                unresolved_count += 1
                if not collect_certificates:
                    # Fast exit during bisection search
                    return JointSLLCertResult(
                        name=cfg.name,
                        status="UNRESOLVED",
                        n_elements=cfg.n_elements,
                        n_subarrays=n_groups,
                        sll_db_target=sll_db_target,
                        rho_sl=rho_sl,
                        rho_eff=rho_eff,
                        delta_joint=delta_joint,
                        phi0_ref=phi0_ref,
                        k_gon=k_gon,
                        worst_j_joint=float(worst_j_joint),
                        subarray_lp_calls=lp_calls,
                        skipped_dirs_prescreen=skipped_dirs,
                        elapsed_sec=time.perf_counter() - t0,
                        phase_indices=phase_indices,
                    )

        if collect_certificates:
            angle_certs.append({"u": float(u), "v": float(v), "directions": dir_certs})

    status = "SEPARATED" if unresolved_count == 0 else "UNRESOLVED"
    return JointSLLCertResult(
        name=cfg.name,
        status=status,
        n_elements=cfg.n_elements,
        n_subarrays=n_groups,
        sll_db_target=sll_db_target,
        rho_sl=rho_sl,
        rho_eff=rho_eff,
        delta_joint=delta_joint,
        phi0_ref=phi0_ref,
        k_gon=k_gon,
        worst_j_joint=float(worst_j_joint),
        subarray_lp_calls=lp_calls,
        skipped_dirs_prescreen=skipped_dirs,
        elapsed_sec=time.perf_counter() - t0,
        phase_indices=phase_indices,
        angle_certificates=angle_certs if (status == "SEPARATED" and collect_certificates) else [],
    )


def find_tightest_joint_sll_db(
    cfg: PlanarReflectarray2DConfig,
    block_x: int = 8,
    block_y: int = 8,
    k_gon: int = 16,
    lo_db: float = -35.0,
    hi_db: float = -5.0,
    tol_db: float = 0.02,
) -> Tuple[float, JointSLLCertResult]:
    """Bisect to find the tightest certifiable joint SLL upper bound (dB) and its full certificate."""
    lo, hi = lo_db, hi_db
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        res = certify_joint_sll_2d(
            cfg, sll_db_target=mid, block_x=block_x, block_y=block_y, k_gon=k_gon, collect_certificates=False
        )
        if res.status == "SEPARATED":
            hi = mid
        else:
            lo = mid
        if hi - lo <= tol_db:
            break
    # Generate final full certificate at `hi` (rounded up by 0.01 dB for rational audit margin)
    sll_cert_db = round(hi + 0.01, 4)
    final_res = certify_joint_sll_2d(
        cfg, sll_db_target=sll_cert_db, block_x=block_x, block_y=block_y, k_gon=k_gon, collect_certificates=True
    )
    return sll_cert_db, final_res


def compute_independent_sll_bound_db(
    cfg: PlanarReflectarray2DConfig,
    block_x: int = 8,
    block_y: int = 8,
    k_gon: int = 16,
) -> Tuple[float, float]:
    """
    Baseline independent mainlobe/sidelobe relaxation:
      SLL_indep = (max_SL_upper + tau_mc + tau_cont) / (min_ML_lower - tau_mc)
    where SL upper bound and ML lower bound are computed independently (ignoring d and rho correlation).
    Returns (sll_indep_db, elapsed_sec).
    """
    t0 = time.perf_counter()
    if cfg.phase_indices is not None:
        psi = np.array(
            [(int(idx) % (1 << b)) * (2.0 * math.pi / (1 << b)) for b, idx in zip(cfg.bit_allocation, cfg.phase_indices)],
            dtype=np.float64,
        )
    else:
        _, psi = quantize_2d_phases_nearest(cfg)

    Phi = np.array(cfg.deformation_modes, dtype=np.float64)
    m_modes = len(cfg.mode_half_widths)
    weights = np.array(cfg.weights, dtype=np.float64)
    h_ellip, _, _ = compute_ellipsoid_phase_half_widths(Phi, cfg.mode_half_widths, cfg.gamma_therm)
    cos_pi_k = inscribed_polygon_factor(k_gon)

    # 1. Independent worst-case mainlobe lower bound (at nominal phi0)
    af0_nom = evaluate_lossy_2d_af(cfg, cfg.scan_u0, cfg.scan_v0, (0.0,) * m_modes, psi)
    phi0 = math.atan2(af0_nom.imag, af0_nom.real)
    theta_0 = nominal_2d_phases(cfg, cfg.scan_u0, cfg.scan_v0, psi)
    # Lower bound on sum_n w_n rho_n cos(theta_0 - phi0 + delta_n)
    psi0_lo = theta_0 - phi0 - h_ellip
    psi0_hi = theta_0 - phi0 + h_ellip
    two_pi = 2.0 * math.pi
    has_min = np.ceil((psi0_lo - math.pi) / two_pi) <= np.floor((psi0_hi - math.pi) / two_pi)
    c_min = np.where(has_min, -1.0, np.minimum(np.cos(psi0_lo), np.cos(psi0_hi)))
    ml_lower = float(np.sum(weights * np.where(c_min >= 0.0, cfg.rho_lo * c_min, cfg.rho_hi * c_min))) - cfg.tau_mc_margin

    # 2. Independent worst-case sidelobe upper bound (via LP with inflection-split lossy hull)
    angles_k = 2.0 * math.pi * np.arange(k_gon, dtype=np.float64) / k_gon
    subarrays = partition_2d_subarrays(cfg.nx, cfg.ny, block_x, block_y)
    sl_max = 0.0
    for u, v in cfg.sidelobe_uv:
        theta_sl = nominal_2d_phases(cfg, u, v, psi)
        for k in range(k_gon):
            alpha_k = float(angles_k[k])
            gamma_sl = theta_sl - alpha_k
            total_u = 0.0
            for g in range(len(subarrays)):
                A_g, b_g, lb_g, ub_g, _ = _build_joint_subarray_lp(
                    subarrays[g], gamma_sl, h_ellip, Phi, cfg.mode_half_widths, cfg.rho_lo, cfg.rho_hi
                )
                q_g = np.zeros(m_modes + len(subarrays[g]), dtype=np.float64)
                q_g[m_modes:] = weights[subarrays[g]]
                res = linprog(c=-q_g, A_ub=A_g, b_ub=b_g, bounds=list(zip(lb_g.tolist(), ub_g.tolist())), method="highs")
                if res.success and res.fun is not None:
                    total_u += float(-res.fun)
                else:
                    total_u += float(np.sum(weights[subarrays[g]] * cfg.rho_hi))
            sl_max = max(sl_max, total_u / cos_pi_k)

    sl_upper = sl_max + cfg.tau_mc_margin + cfg.tau_cont_margin
    sll_indep_db = 20.0 * math.log10(sl_upper / max(ml_lower, 1e-12))
    return float(sll_indep_db), time.perf_counter() - t0
