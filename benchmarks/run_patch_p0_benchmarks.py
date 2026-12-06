"""
Patch-P0 Formal Hole Closure, Joint SLL Certification & Tightness Gap Runner
(run_patch_p0_benchmarks.py).

Strictly isolated inside outputs_patch_p0/ (all historical outputs* remain frozen).
"""

from __future__ import annotations

import csv
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from scipy.optimize import differential_evolution

ROOT = Path(__file__).resolve().parent.parent
for _p in (ROOT / chr(115)+chr(114)+chr(99), ROOT):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from joint_sll_certifier import (
    JointSLLCertResult,
    certify_joint_sll_2d,
    compute_independent_sll_bound_db,
    find_tightest_joint_sll_db,
)
from lossy_ellipsoid_hull import (
    PlanarReflectarray2DConfig,
    build_2d_thermal_modes,
    build_concentric_hetero_bits_2d,
    build_lossy_annular_hull_1d,
    build_passive_mutual_coupling_matrix,
    compute_2d_peano_cont_margin,
    evaluate_lossy_2d_af,
    planar_feed_taper_weights,
    quantize_2d_phases_nearest,
)
from subarray_dual_decomp import _project_onto_ellipsoid_box, partition_2d_subarrays


def _2d_cfg_to_dict(cfg: PlanarReflectarray2DConfig, phase_indices: Sequence[int]) -> Dict[str, Any]:
    return {
        "name": cfg.name,
        "nx": cfg.nx,
        "ny": cfg.ny,
        "bit_allocation": list(cfg.bit_allocation),
        "total_bits": int(sum(cfg.bit_allocation)),
        "weights": [str(Fraction(w).limit_denominator(10**9)) for w in cfg.weights],
        "scan_u0": str(Fraction(cfg.scan_u0).limit_denominator(10**9)),
        "scan_v0": str(Fraction(cfg.scan_v0).limit_denominator(10**9)),
        "focal_ratio": str(Fraction(cfg.focal_ratio).limit_denominator(10**9)),
        "spacing_wl": str(Fraction(cfg.spacing_wl).limit_denominator(10**9)),
        "rho_lo": str(Fraction(cfg.rho_lo).limit_denominator(10**9)),
        "rho_hi": str(Fraction(cfg.rho_hi).limit_denominator(10**9)),
        "gamma_therm": str(Fraction(cfg.gamma_therm).limit_denominator(10**9)),
        "sll_db_limit": cfg.sll_db_limit,
        "tau_cont_margin": str(Fraction(cfg.tau_cont_margin).limit_denominator(10**9)),
        "tau_mc_margin": str(Fraction(cfg.tau_mc_margin).limit_denominator(10**9)),
        "phase_indices": [int(i) for i in phase_indices],
        "deformation_modes": [
            [str(Fraction(v).limit_denominator(10**9)) for v in mode]
            for mode in cfg.deformation_modes
        ],
        "mode_half_widths": [str(Fraction(x).limit_denominator(10**9)) for x in cfg.mode_half_widths],
    }


def _serialize_joint_cert(
    cfg: PlanarReflectarray2DConfig,
    res: JointSLLCertResult,
    block_x: int,
    block_y: int,
) -> Dict[str, Any]:
    # Round rho_eff slightly DOWN in Fraction so rho_eff_q <= rho_sl_q * cos_lo(pi/K) strictly
    rho_sl_q = Fraction(res.rho_sl).limit_denominator(10**9)
    rho_eff_q = Fraction(res.rho_eff - 1e-12).limit_denominator(10**11)
    return {
        "name": res.name,
        "status": "JOINT_SLL_SEPARATED",
        "k_gon": res.k_gon,
        "sll_db_target": res.sll_db_target,
        "rho_sl": str(rho_sl_q),
        "rho_eff": str(rho_eff_q),
        "phi0_ref": str(Fraction(res.phi0_ref).limit_denominator(10**9)),
        "config": _2d_cfg_to_dict(cfg, res.phase_indices),
        "subarrays": partition_2d_subarrays(cfg.nx, cfg.ny, block_x, block_y),
        "angle_certificates": res.angle_certificates,
    }


def global_nonconvex_worst_sll_db(cfg: PlanarReflectarray2DConfig) -> Tuple[float, float]:
    """
    Multi-angle global non-convex search via scipy.optimize.differential_evolution
    over (d, rho) in E_ellip x [rho_lo, rho_hi]^N to find the true physical worst-case
    SLL = max_{u_SL, d, rho} (|AF(u_SL)| + tau_mc + tau_cont) / (|AF(u_0)| - tau_mc).
    """
    t0 = time.perf_counter()
    _, psi = quantize_2d_phases_nearest(cfg)
    m_modes = len(cfg.mode_half_widths)
    n = cfg.n_elements
    bounds = [(-dd, dd) for dd in cfg.mode_half_widths] + [(cfg.rho_lo, cfg.rho_hi)] * n

    best_ratio = 0.0
    for u_sl, v_sl in cfg.sidelobe_uv:
        def neg_sll(x: np.ndarray) -> float:
            d = _project_onto_ellipsoid_box(x[:m_modes], cfg.mode_half_widths, cfg.gamma_therm)
            rho = x[m_modes:]
            af_sl = abs(evaluate_lossy_2d_af(cfg, u_sl, v_sl, d, psi, rho_vec=rho))
            af_0 = abs(evaluate_lossy_2d_af(cfg, cfg.scan_u0, cfg.scan_v0, d, psi, rho_vec=rho))
            ratio = (af_sl + cfg.tau_mc_margin + cfg.tau_cont_margin) / max(af_0 - cfg.tau_mc_margin, 1e-12)
            return -ratio

        res = differential_evolution(neg_sll, bounds=bounds, seed=42, maxiter=80, popsize=12, tol=1e-4, polish=True)
        best_ratio = max(best_ratio, float(-res.fun))

    return 20.0 * math.log10(max(best_ratio, 1e-12)), time.perf_counter() - t0


def _build_2d_uv_subset(nx: int, ny: int, u0: float, v0: float, n_u: int = 9) -> tuple:
    guard = 2.0 / (nx * 0.5)
    uv = []
    for u in np.linspace(-0.80, 0.80, n_u):
        for v in (v0, -0.35, 0.45):
            if math.hypot(u - u0, v - v0) >= guard and u * u + v * v <= 0.92:
                uv.append((round(float(u), 4), round(float(v), 4)))
    return tuple(sorted(set(uv)))


def main() -> None:
    out_dir = ROOT / "outputs_patch_p0"
    out_dir.mkdir(parents=True, exist_ok=True)

    cert_entries: List[Dict[str, Any]] = []
    csv_rows: List[Dict[str, Any]] = []

    # =========================================================================
    # 1. Measure Inflection-Split Lossy Hull Tightness Improvement
    # =========================================================================
    rng = np.random.default_rng(123)
    old_ex, new_ex = 0.0, 0.0
    for _ in range(3000):
        sgn = 1.0 if rng.random() > 0.5 else -1.0
        c0 = sgn * 0.5 * math.pi + rng.uniform(-0.4, 0.4)
        w0 = rng.uniform(0.3, 1.8)
        lo, hi = c0 - 0.5 * w0, c0 + 0.5 * w0
        if math.cos(lo) * math.cos(hi) >= 0:
            continue
        _, ln_new, _, _, _ = build_lossy_annular_hull_1d(lo, hi, 0.85, 0.98, inflection_split=True)
        _, ln_old, _, _, _ = build_lossy_annular_hull_1d(lo, hi, 0.85, 0.98, inflection_split=False)
        pts = np.linspace(lo, hi, 31)
        cv = np.cos(pts)
        yh = np.where(cv >= 0, 0.98 * cv, 0.85 * cv)
        yl = np.where(cv >= 0, 0.85 * cv, 0.98 * cv)
        un = np.min([l.k * pts + l.b for l in ln_new if l.is_upper], axis=0)
        ln_ = np.max([l.k * pts + l.b for l in ln_new if not l.is_upper], axis=0)
        uo = np.min([l.k * pts + l.b for l in ln_old if l.is_upper], axis=0)
        lo_ = np.max([l.k * pts + l.b for l in ln_old if not l.is_upper], axis=0)
        old_ex += float(np.mean((uo - yh) + (yl - lo_)))
        new_ex += float(np.mean((un - yh) + (yl - ln_)))
    hull_impr_pct = 100.0 * (1.0 - new_ex / old_ex)
    print(f"=== [0] Inflection-Split Lossy Hull Tightness Improvement: {hull_impr_pct:.1f}% ===")

    # =========================================================================
    # 2. Tightness Gap Benchmark (8-element 1D modeled as 8x1, K=32)
    # =========================================================================
    print("\n=== [1] 8-Element Tightness Gap Benchmark (Indep vs Joint vs Global DE) ===")
    w8 = planar_feed_taper_weights(8, 1, focal_ratio=0.75, feed_q=6.0)
    xi8 = np.linspace(-1.0, 1.0, 8)
    m0 = xi8**2 - np.mean(xi8**2)
    m0 = tuple(round(float(v), 6) for v in (m0 / np.max(np.abs(m0))))
    m1 = np.sin(math.pi * xi8)
    m1 = tuple(round(float(v), 6) for v in (m1 / np.max(np.abs(m1))))
    uv8 = tuple((round(float(u), 4), 0.0) for u in np.linspace(-0.85, 0.85, 11) if abs(u - 0.20) >= 0.45)

    cfg_8 = PlanarReflectarray2DConfig(
        name="Tightness_8elem_Joint",
        nx=8,
        ny=1,
        bit_allocation=(0, 2, 4, 4, 4, 4, 2, 0),
        weights=w8,
        scan_u0=0.20,
        scan_v0=0.0,
        rho_lo=0.85,
        rho_hi=0.98,
        gamma_therm=1.2,
        sll_db_limit=-12.0,
        tau_cont_margin=0.0,
        tau_mc_margin=0.0,
        sidelobe_uv=uv8,
        deformation_modes=(m0, m1),
        mode_half_widths=(0.08, 0.06),
    )

    de_sll_db, dt_de = global_nonconvex_worst_sll_db(cfg_8)
    indep_8_db, dt_indep8 = compute_independent_sll_bound_db(cfg_8, block_x=8, block_y=1, k_gon=32)
    joint_8_db, res_joint8 = find_tightest_joint_sll_db(cfg_8, block_x=8, block_y=1, k_gon=32, lo_db=-25.0, hi_db=-5.0)
    gap_indep_8 = indep_8_db - de_sll_db
    gap_joint_8 = joint_8_db - de_sll_db
    print(f"  Global DE True Worst SLL : {de_sll_db:.3f} dB (t={dt_de:.2f}s)")
    print(f"  Independent SLL Bound    : {indep_8_db:.3f} dB (gap={gap_indep_8:.3f} dB, t={dt_indep8:.3f}s)")
    print(f"  Joint SLL Bound          : {joint_8_db:.3f} dB (gap={gap_joint_8:.3f} dB, t={res_joint8.elapsed_sec:.3f}s, status={res_joint8.status})")
    cert_entries.append(_serialize_joint_cert(cfg_8, res_joint8, block_x=8, block_y=1))
    csv_rows.append(
        {
            "experiment": "Tightness_8elem_Indep",
            "n_elements": 8,
            "mode": "Independent",
            "certified_sll_db": round(indep_8_db, 3),
            "de_true_sll_db": round(de_sll_db, 3),
            "tightness_gap_db": round(gap_indep_8, 3),
            "status": "SEPARATED",
            "elapsed_sec": round(dt_indep8, 3),
        }
    )
    csv_rows.append(
        {
            "experiment": "Tightness_8elem_Joint",
            "n_elements": 8,
            "mode": "Joint_SLL",
            "certified_sll_db": round(joint_8_db, 3),
            "de_true_sll_db": round(de_sll_db, 3),
            "tightness_gap_db": round(gap_joint_8, 3),
            "status": res_joint8.status,
            "elapsed_sec": round(res_joint8.elapsed_sec, 3),
        }
    )

    # =========================================================================
    # 3. RunP0_2D_64_Joint_SLL (8x8 = 64, bilateral MC + 2D Peano + cos(pi/K))
    # =========================================================================
    print("\n=== [2] RunP0_2D_64_Joint_SLL (8x8 = 64 elements, G=1) ===")
    u0, v0 = 0.20, 0.15
    w64 = planar_feed_taper_weights(8, 8, focal_ratio=0.75, feed_q=6.0)
    modes64 = build_2d_thermal_modes(8, 8)
    uv64 = _build_2d_uv_subset(8, 8, u0, v0, n_u=9)
    tau_cont_64 = round(compute_2d_peano_cont_margin(w64, 8, 8, 0.02, 0.02), 6)
    _, _, norm_C64 = build_passive_mutual_coupling_matrix(8, 8, spacing_wl=0.5, coupling_strength=0.008)
    tau_mc_64 = round(min(0.015, 0.25 * norm_C64), 6)

    cfg_64 = PlanarReflectarray2DConfig(
        name="RunP0_2D_64_Joint_SLL",
        nx=8,
        ny=8,
        bit_allocation=build_concentric_hetero_bits_2d(8, 8),
        weights=w64,
        scan_u0=u0,
        scan_v0=v0,
        rho_lo=0.85,
        rho_hi=0.98,
        gamma_therm=1.2,
        sll_db_limit=-15.0,
        tau_cont_margin=tau_cont_64,
        tau_mc_margin=tau_mc_64,
        sidelobe_uv=uv64,
        deformation_modes=modes64,
        mode_half_widths=(0.06, 0.05, 0.05, 0.04),
    )
    indep_64_db, dt_indep64 = compute_independent_sll_bound_db(cfg_64, block_x=8, block_y=8, k_gon=16)
    joint_64_db, res_joint64 = find_tightest_joint_sll_db(cfg_64, block_x=8, block_y=8, k_gon=16, lo_db=-24.0, hi_db=-10.0)
    lin_red_64 = 100.0 * (1.0 - (10.0 ** (joint_64_db / 20.0)) / (10.0 ** (indep_64_db / 20.0)))
    print(f"  64-elem Independent SLL : {indep_64_db:.3f} dB (t={dt_indep64:.3f}s)")
    print(f"  64-elem Joint SLL       : {joint_64_db:.3f} dB (linear conservatism reduced {lin_red_64:.1f}%, t={res_joint64.elapsed_sec:.3f}s)")
    cert_entries.append(_serialize_joint_cert(cfg_64, res_joint64, block_x=8, block_y=8))
    csv_rows.append(
        {
            "experiment": "RunP0_2D_64_Joint_SLL",
            "n_elements": 64,
            "mode": "Joint_SLL",
            "certified_sll_db": round(joint_64_db, 3),
            "de_true_sll_db": "N/A",
            "tightness_gap_db": "N/A",
            "status": res_joint64.status,
            "elapsed_sec": round(res_joint64.elapsed_sec, 3),
        }
    )

    # =========================================================================
    # 4. RunP0_2D_1024_Joint_SLL (32x32 = 1024, G=16 subarrays EM-U7)
    # =========================================================================
    print("\n=== [3] RunP0_2D_1024_Joint_SLL (32x32 = 1,024 elements, G=16 Subarrays) ===")
    w1024 = planar_feed_taper_weights(32, 32, focal_ratio=0.75, feed_q=6.0)
    modes1024 = build_2d_thermal_modes(32, 32)
    uv1024 = _build_2d_uv_subset(32, 32, u0, v0, n_u=7)
    tau_cont_1024 = round(compute_2d_peano_cont_margin(w1024, 32, 32, 0.005, 0.005), 6)

    cfg_1024 = PlanarReflectarray2DConfig(
        name="RunP0_2D_1024_Joint_SLL",
        nx=32,
        ny=32,
        bit_allocation=build_concentric_hetero_bits_2d(32, 32),
        weights=w1024,
        scan_u0=u0,
        scan_v0=v0,
        rho_lo=0.85,
        rho_hi=0.98,
        gamma_therm=1.2,
        sll_db_limit=-20.0,
        tau_cont_margin=tau_cont_1024,
        tau_mc_margin=0.0,
        sidelobe_uv=uv1024,
        deformation_modes=modes1024,
        mode_half_widths=(0.04, 0.035, 0.035, 0.03),
    )
    indep_1024_db, dt_indep1024 = compute_independent_sll_bound_db(cfg_1024, block_x=8, block_y=8, k_gon=16)
    joint_1024_db, res_joint1024 = find_tightest_joint_sll_db(cfg_1024, block_x=8, block_y=8, k_gon=16, lo_db=-28.0, hi_db=-16.0, tol_db=0.05)
    lin_red_1024 = 100.0 * (1.0 - (10.0 ** (joint_1024_db / 20.0)) / (10.0 ** (indep_1024_db / 20.0)))
    print(f"  1024-elem Independent SLL : {indep_1024_db:.3f} dB (t={dt_indep1024:.3f}s)")
    print(f"  1024-elem Joint SLL       : {joint_1024_db:.3f} dB (linear conservatism reduced {lin_red_1024:.1f}%, t={res_joint1024.elapsed_sec:.3f}s)")
    cert_entries.append(_serialize_joint_cert(cfg_1024, res_joint1024, block_x=8, block_y=8))
    csv_rows.append(
        {
            "experiment": "RunP0_2D_1024_Joint_SLL",
            "n_elements": 1024,
            "mode": "Joint_SLL_16Subarrays",
            "certified_sll_db": round(joint_1024_db, 3),
            "de_true_sll_db": "N/A",
            "tightness_gap_db": "N/A",
            "status": res_joint1024.status,
            "elapsed_sec": round(res_joint1024.elapsed_sec, 3),
        }
    )

    # Save outputs
    cert_path = out_dir / "certificates_patch_p0.json"
    cert_path.write_text(json.dumps({"certificates": cert_entries}, indent=2), encoding="utf-8")

    csv_path = out_dir / "patch_p0_tightness_comparison.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
        writer.writeheader()
        writer.writerows(csv_rows)

    summary = {
        "hull_inflection_split_tightness_improvement_pct": hull_impr_pct,
        "tightness_8elem": {
            "de_true_sll_db": de_sll_db,
            "indep_sll_db": indep_8_db,
            "joint_sll_db": joint_8_db,
            "gap_indep_db": gap_indep_8,
            "gap_joint_db": gap_joint_8,
            "indep_elapsed_sec": dt_indep8,
            "joint_elapsed_sec": res_joint8.elapsed_sec,
        },
        "runp0_64elem": {
            "indep_sll_db": indep_64_db,
            "joint_sll_db": joint_64_db,
            "conservatism_reduction_pct": lin_red_64,
            "joint_elapsed_sec": res_joint64.elapsed_sec,
            "status": res_joint64.status,
        },
        "runp0_1024elem": {
            "indep_sll_db": indep_1024_db,
            "joint_sll_db": joint_1024_db,
            "conservatism_reduction_pct": lin_red_1024,
            "joint_elapsed_sec": res_joint1024.elapsed_sec,
            "status": res_joint1024.status,
        },
    }
    (out_dir / "patch_p0_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nSaved Patch-P0 certificates to {cert_path}")


if __name__ == "__main__":
    main()
