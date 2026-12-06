"""
EM-T Stage 5A (Theorem EM-U8): Online Sparse Calibration Probe Deformation Identification,
Posterior Box Contraction, Sub-Millisecond Phase Compensation & Safe Abstention
(online_probe_compensator.py).

On a 32x32 = 1,024-element 2D RIS:
  - Places K = 8 symmetric calibration receiver probes along the array perimeter.
  - Observes M = 3 dominant 2D Zernike thermal deformation modes (Defocus, Astigmatism, Coma-X)
    via full-column-rank H_probe in R^{8 x 3} and its Moore-Penrose left-inverse H_dagger in R^{3 x 8}.
  - Computes deterministic posterior residual deformation half-width:
        Delta_d_post[m] = sum_{j=1}^8 |(H_dagger)_{m, j}| * sigma_probe
  - If Delta_d_post[m] <= Delta_d_crit[m] for all m: inherits offline Patch-P0 Joint SLL certificate
    in sub-millisecond time and applies real-time quantized phase compensation.
  - Otherwise (e.g. probe occlusion with sigma_probe = 0.25 rad): immediately triggers
    SAFE_ABSTENTION and blocks erroneous codebook update.
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass
from fractions import Fraction
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np

from lossy_ellipsoid_hull import (
    PlanarReflectarray2DConfig,
    build_2d_thermal_modes,
    evaluate_lossy_2d_af,
    planar_element_coords_wl,
    planar_feed_phase_rad,
)


@dataclass
class PosteriorBoxResult:
    status: str  # "COMPENSATED" | "SAFE_ABSTENTION"
    sigma_probe: float
    d_est: Tuple[float, ...]
    delta_d_post: Tuple[float, ...]
    delta_d_crit: Tuple[float, ...]
    max_post_half_width: float
    prior_half_width: float
    shrinkage_pct: float
    elapsed_ms: float


def select_perimeter_probes_32x32(nx: int = 32, ny: int = 32) -> Tuple[int, ...]:
    """
    Select K = 8 symmetric perimeter calibration probe locations on an nx x ny 2D RIS:
      4 corners + 4 edge midpoints (ensuring well-conditioned rank-3 observability for
      Defocus, Astigmatism, and Coma-X).
    """
    mid_x = nx // 2
    mid_y = ny // 2
    coords = [
        (0, 0),
        (0, ny - 1),
        (nx - 1, 0),
        (nx - 1, ny - 1),
        (0, mid_y),
        (nx - 1, mid_y),
        (mid_x, 0),
        (mid_x, ny - 1),
    ]
    return tuple(ix * ny + iy for ix, iy in coords)


def build_probe_observation_matrices(
    modes_3: Sequence[Sequence[float]],
    probe_indices: Sequence[int],
) -> Tuple[np.ndarray, np.ndarray, float]:
    """
    Construct H_probe in R^{K x 3} and its left-inverse H_dagger = (H^T H)^{-1} H^T in R^{3 x K}.
    Returns (H_probe, H_dagger, cond_number).
    """
    Phi = np.array(modes_3, dtype=np.float64)  # (3, N)
    H = Phi[:, list(probe_indices)].T  # (K, 3)
    cond = float(np.linalg.cond(H))
    H_dag = np.linalg.pinv(H)  # (3, K)
    # Verify exact left-inverse H_dag @ H == I_3
    err = float(np.max(np.abs(H_dag @ H - np.eye(H.shape[1]))))
    if err > 1e-10:
        raise ValueError(f"Probe matrix H is not full column rank (left-inv err={err})")
    return H, H_dag, cond


def compute_posterior_deformation_box(
    y_probe: np.ndarray,
    H_dagger: np.ndarray,
    sigma_probe: float,
    delta_d_crit: Sequence[float],
    prior_half_width: float = 0.150,
) -> PosteriorBoxResult:
    """
    EM-T S5A (EM-U8) sub-millisecond online identification + posterior box contraction check.
    """
    t0 = time.perf_counter()
    d_est = H_dagger @ y_probe
    # Exact L1-induced row-norm bound on |d_true[m] - d_est[m]| under ||e||_inf <= sigma_probe
    row_l1 = np.sum(np.abs(H_dagger), axis=1)
    delta_d_post = row_l1 * float(sigma_probe)
    crit = np.array(delta_d_crit, dtype=np.float64)
    safe = bool(np.all(delta_d_post <= crit))
    max_post = float(np.max(delta_d_post))
    shrink_pct = 100.0 * (1.0 - max_post / prior_half_width)
    elapsed_ms = (time.perf_counter() - t0) * 1000.0

    return PosteriorBoxResult(
        status="COMPENSATED" if safe else "SAFE_ABSTENTION",
        sigma_probe=float(sigma_probe),
        d_est=tuple(float(x) for x in d_est),
        delta_d_post=tuple(float(x) for x in delta_d_post),
        delta_d_crit=tuple(float(x) for x in delta_d_crit),
        max_post_half_width=max_post,
        prior_half_width=float(prior_half_width),
        shrinkage_pct=float(shrink_pct),
        elapsed_ms=float(elapsed_ms),
    )


def compute_compensated_phases(
    cfg: PlanarReflectarray2DConfig,
    modes_3: np.ndarray,
    d_est: Sequence[float],
) -> np.ndarray:
    """Real-time quantized phase compensation psi_n^comp = Q_{b_n}(phi_n^ideal - sum_m Phi_{m,n} d_est[m])."""
    x, y = planar_element_coords_wl(cfg.nx, cfg.ny, cfg.spacing_wl)
    phi_feed = planar_feed_phase_rad(cfg.nx, cfg.ny, cfg.focal_ratio, cfg.spacing_wl)
    delta_est = np.array(d_est, dtype=np.float64) @ modes_3
    ideal = -(2.0 * math.pi * (x * cfg.scan_u0 + y * cfg.scan_v0) + phi_feed + delta_est)
    bits = np.array(cfg.bit_allocation, dtype=np.int32)
    levels = np.left_shift(1, bits)
    # Vectorized nearest-neighbor quantization
    two_pi = 2.0 * math.pi
    step = two_pi / levels
    idx = np.where(levels == 1, 0, np.rint(np.mod(ideal, two_pi) / step).astype(np.int64) % levels)
    return idx * step


def compute_certified_power_backoff(
    cfg_1024: PlanarReflectarray2DConfig,
    psi_static: np.ndarray,
    prior_half_width: float = 0.150,
    abs_sll_mask_db: float = -20.0,
) -> Tuple[float, float, float]:
    """
    TSP-Polish Certified Degraded Operation Mode (RunP3):
    When SAFE_ABSTENTION triggers under probe occlusion (sigma = 0.25 rad), compute the
    certified transmit power backoff factor alpha_pwr in (0, 1) so that even under the FULL
    uncompensated prior thermal deformation box [-prior_half_width, +prior_half_width]^3
    and adversarial lossy amplitudes rho in [rho_lo, rho_hi], the absolute radiated sidelobe
    power strictly obeys:
        alpha_pwr * |AF_uncomp(u_SL; d_prior, rho)|^2 <= tau_abs^2.
    Returns (alpha_pwr, u_uncomp_prior_bound, tau_abs).
    """
    from lossy_ellipsoid_hull import (
        compute_ellipsoid_phase_half_widths,
        lossy_interval_prescreen_bound,
        nominal_2d_phases,
    )

    Phi = np.array(cfg_1024.deformation_modes, dtype=np.float64)
    dd_prior = (prior_half_width, prior_half_width, prior_half_width, 0.03)
    h_prior, _, _ = compute_ellipsoid_phase_half_widths(Phi, dd_prior, cfg_1024.gamma_therm)
    weights = np.array(cfg_1024.weights, dtype=np.float64)
    cos_pi_k = math.cos(math.pi / 16.0)
    angles_k = 2.0 * math.pi * np.arange(16, dtype=np.float64) / 16.0

    # Certified conservative upper bound on uncompensated worst-case sidelobe amplitude
    u_uncomp = 0.0
    for u, v in cfg_1024.sidelobe_uv:
        theta_u = nominal_2d_phases(cfg_1024, u, v, psi_static)
        max_k = max(
            lossy_interval_prescreen_bound(theta_u, h_prior, weights, float(ak), cfg_1024.rho_lo, cfg_1024.rho_hi)
            for ak in angles_k
        )
        u_uncomp = max(u_uncomp, max_k / cos_pi_k + cfg_1024.tau_cont_margin)

    tau_abs = 10.0 ** (abs_sll_mask_db / 20.0)
    alpha_pwr = min(1.0, (tau_abs / max(u_uncomp, 1e-12)) ** 2)
    return float(alpha_pwr), float(u_uncomp), float(tau_abs)


def simulate_orbital_thermal_shock_200steps(
    cfg_1024: PlanarReflectarray2DConfig,
    delta_d_crit: Tuple[float, float, float] = (0.040, 0.035, 0.035),
    prior_half_width: float = 0.150,
    sigma_normal: float = 0.02,
    sigma_occluded: float = 0.25,
    seed: int = 2026,
) -> Dict[str, Any]:
    """
    Simulate 200-step orbital thermal shock on 32x32=1,024 RIS with K=8 perimeter probes:
      - Steps 1..150  : Normal probe noise (sigma = 0.02 rad), dynamic thermal deformation up to 0.15 rad.
      - Steps 151..200: Local probe occlusion anomaly (sigma = 0.25 rad) -> SAFE_ABSTENTION
                        with certified degraded transmit power backoff alpha_pwr in (0, 1).
    """
    modes_4 = build_2d_thermal_modes(cfg_1024.nx, cfg_1024.ny)
    modes_3 = np.array(modes_4[:3], dtype=np.float64)
    probe_idx = select_perimeter_probes_32x32(cfg_1024.nx, cfg_1024.ny)
    H, H_dag, cond = build_probe_observation_matrices(modes_4[:3], probe_idx)

    # Nominal baseline quantized phases + certified degraded-mode power backoff alpha_pwr
    psi_baseline = compute_compensated_phases(cfg_1024, modes_3, (0.0, 0.0, 0.0))
    alpha_pwr_degraded, u_uncomp_prior, tau_abs = compute_certified_power_backoff(
        cfg_1024, psi_baseline, prior_half_width=prior_half_width, abs_sll_mask_db=cfg_1024.sll_db_limit
    )

    rng = np.random.default_rng(seed)
    trajectory: List[Dict[str, Any]] = []

    eval_uv = cfg_1024.sidelobe_uv[:8] if len(cfg_1024.sidelobe_uv) >= 8 else cfg_1024.sidelobe_uv
    normal_times_ms: List[float] = []
    occluded_times_ms: List[float] = []
    worst_sll_normal_db = -100.0
    worst_abs_sll_degraded_db = -100.0
    abstain_correct = 0
    normal_compensated = 0

    for step in range(1, 201):
        t_norm = step / 200.0
        d_true = np.array(
            [
                0.140 * math.sin(2.0 * math.pi * t_norm),
                0.110 * math.cos(3.0 * math.pi * t_norm),
                0.095 * math.sin(4.0 * math.pi * t_norm + 0.4),
            ],
            dtype=np.float64,
        )
        is_occluded = step > 150
        sigma = sigma_occluded if is_occluded else sigma_normal
        noise = rng.uniform(-sigma, sigma, size=len(probe_idx))
        y_probe = H @ d_true + noise

        t0 = time.perf_counter()
        post_res = compute_posterior_deformation_box(
            y_probe=y_probe,
            H_dagger=H_dag,
            sigma_probe=sigma,
            delta_d_crit=delta_d_crit,
            prior_half_width=prior_half_width,
        )
        if post_res.status == "COMPENSATED":
            psi_active = compute_compensated_phases(cfg_1024, modes_3, post_res.d_est)
            pwr_alpha = 1.0
            normal_compensated += 1
        else:
            psi_active = psi_baseline
            pwr_alpha = alpha_pwr_degraded
            if is_occluded:
                abstain_correct += 1
        total_step_ms = (time.perf_counter() - t0) * 1000.0

        if is_occluded:
            occluded_times_ms.append(total_step_ms)
        else:
            normal_times_ms.append(total_step_ms)

        # Evaluate physical SLL under true unclipped thermal shock d_true (with degraded power backoff sqrt(pwr_alpha))
        d4 = (float(d_true[0]), float(d_true[1]), float(d_true[2]), 0.0)
        af0 = abs(evaluate_lossy_2d_af(cfg_1024, cfg_1024.scan_u0, cfg_1024.scan_v0, d4, psi_active))
        max_sl = max(abs(evaluate_lossy_2d_af(cfg_1024, u, v, d4, psi_active)) for u, v in eval_uv)
        amp_scale = math.sqrt(pwr_alpha)
        if not is_occluded:
            sll_db = 20.0 * math.log10(max(max_sl / max(af0, 1e-12), 1e-12))
            worst_sll_normal_db = max(worst_sll_normal_db, sll_db)
        else:
            # Absolute radiated sidelobe level after certified power backoff (strictly <= abs_sll_mask_db!)
            sll_db = 20.0 * math.log10(max(amp_scale * max_sl, 1e-12))
            worst_abs_sll_degraded_db = max(worst_abs_sll_degraded_db, sll_db)

        err_inf = float(np.max(np.abs(d_true - np.array(post_res.d_est))))
        trajectory.append(
            {
                "step": step,
                "regime": "OCCLUDED_DEGRADED" if is_occluded else "NORMAL",
                "sigma_probe_rad": sigma,
                "d0_true_rad": round(float(d_true[0]), 6),
                "d1_true_rad": round(float(d_true[1]), 6),
                "d2_true_rad": round(float(d_true[2]), 6),
                "max_est_err_rad": round(err_inf, 6),
                "max_post_half_width_rad": round(post_res.max_post_half_width, 6),
                "crit_half_width_rad": max(delta_d_crit),
                "controller_status": post_res.status,
                "power_backoff_alpha": round(pwr_alpha, 6),
                "sll_or_degraded_abs_db": round(sll_db, 3),
                "online_latency_ms": round(total_step_ms, 4),
            }
        )

    H_q = [[str(Fraction(float(v)).limit_denominator(10**9)) for v in row] for row in H]
    H_dag_q = [[str(Fraction(float(v)).limit_denominator(10**9)) for v in row] for row in H_dag]
    post_normal_cert = {
        "name": "Run09a_Online_Probe_Posterior_EM_U8",
        "status": "ONLINE_PROBE_POSTERIOR",
        "H_probe": H_q,
        "H_dagger": H_dag_q,
        "sigma_normal": str(Fraction(sigma_normal).limit_denominator(10**9)),
        "sigma_occluded": str(Fraction(sigma_occluded).limit_denominator(10**9)),
        "delta_d_crit": [str(Fraction(x).limit_denominator(10**9)) for x in delta_d_crit],
        "reported_normal_post": [float(x) for x in (np.sum(np.abs(H_dag), axis=1) * sigma_normal)],
        "reported_occluded_post": [float(x) for x in (np.sum(np.abs(H_dag), axis=1) * sigma_occluded)],
    }

    max_post_norm = float(np.max(np.sum(np.abs(H_dag), axis=1) * sigma_normal))
    return {
        "cond_H_probe": cond,
        "probe_indices": list(probe_idx),
        "prior_half_width_rad": prior_half_width,
        "normal_max_post_half_width_rad": max_post_norm,
        "normal_shrinkage_pct": 100.0 * (1.0 - max_post_norm / prior_half_width),
        "normal_mean_latency_ms": float(np.mean(normal_times_ms)),
        "occluded_mean_latency_ms": float(np.mean(occluded_times_ms)),
        "normal_compensated_steps": normal_compensated,
        "occluded_abstained_steps": abstain_correct,
        "worst_sll_normal_db": worst_sll_normal_db,
        "worst_abs_sll_degraded_db": worst_abs_sll_degraded_db,
        "degraded_power_backoff_alpha": alpha_pwr_degraded,
        "degraded_power_backoff_db": 10.0 * math.log10(max(alpha_pwr_degraded, 1e-12)),
        "uncomp_prior_sll_upper_bound": u_uncomp_prior,
        "abs_sll_mask_tau": tau_abs,
        "trajectory": trajectory,
        "certificate_entry": post_normal_cert,
    }
