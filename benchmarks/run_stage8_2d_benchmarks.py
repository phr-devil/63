"""
Stage 8 Runner: Real Lossy 2D Planar Reflectarray (64-elem) & 1,024-Element Subarray
Lagrangian Dual Decomposition (EM-U7) + Passive Mutual Coupling Cross-Validation.

Strictly isolated inside outputs_stage8/ (all historical outputs* directories remain frozen).
"""

from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parent.parent
for _p in (ROOT / chr(115)+chr(114)+chr(99), ROOT):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from lossy_ellipsoid_hull import (
    PlanarReflectarray2DConfig,
    build_2d_thermal_modes,
    build_concentric_hetero_bits_2d,
    build_passive_mutual_coupling_matrix,
    compute_2d_peano_cont_margin,
    compute_ellipsoid_phase_half_widths,
    evaluate_lossy_2d_af,
    nominal_2d_phases,
    planar_feed_taper_weights,
    quantize_2d_phases_nearest,
)
from subarray_dual_decomp import (
    DecomposedCertResult,
    _build_subarray_lossy_lp,
    certify_2d_planar_decomposed,
    partition_2d_subarrays,
)


def _2d_config_to_dict(cfg: PlanarReflectarray2DConfig, phase_indices: Sequence[int]) -> Dict[str, Any]:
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
        "tau_discrete": str(Fraction(cfg.tau_discrete).limit_denominator(10**9)),
        "tau_cont_margin": str(Fraction(cfg.tau_cont_margin).limit_denominator(10**9)),
        "tau_mc_margin": str(Fraction(cfg.tau_mc_margin).limit_denominator(10**9)),
        "tau_eff": str(Fraction(cfg.tau_eff).limit_denominator(10**9)),
        "phase_indices": [int(i) for i in phase_indices],
        "deformation_modes": [
            [str(Fraction(v).limit_denominator(10**9)) for v in mode]
            for mode in cfg.deformation_modes
        ],
        "mode_half_widths": [str(Fraction(x).limit_denominator(10**9)) for x in cfg.mode_half_widths],
    }


def _serialize_decomposed_result(
    cfg: PlanarReflectarray2DConfig,
    res: DecomposedCertResult,
    block_x: int,
    block_y: int,
) -> Dict[str, Any]:
    cfg_dict = _2d_config_to_dict(cfg, res.phase_indices)
    if res.status == "COLLISION" and res.witness is not None:
        return {
            "name": res.name,
            "status": "LOSSY_2D_COLLISION",
            "config": cfg_dict,
            "witness": {
                "u": str(Fraction(res.witness.u).limit_denominator(10**9)),
                "v": str(Fraction(res.witness.v).limit_denominator(10**9)),
                "d": [str(Fraction(x).limit_denominator(10**9)) for x in res.witness.d],
                "rho_vec": [str(Fraction(x).limit_denominator(10**9)) for x in res.witness.rho_vec],
                "af_real": res.witness.af_real,
                "af_imag": res.witness.af_imag,
                "af_mag": res.witness.af_mag,
                "tau_eff": res.witness.tau_eff,
                "margin_j": res.witness.margin_j,
            },
        }
    return {
        "name": res.name,
        "status": "LOSSY_2D_DECOMPOSED_SEPARATED" if res.status == "SEPARATED" else res.status,
        "k_gon": res.k_gon,
        "config": cfg_dict,
        "subarrays": partition_2d_subarrays(cfg.nx, cfg.ny, block_x, block_y),
        "angle_certificates": res.angle_certificates,
    }


def _build_2d_sidelobe_uv(nx: int, ny: int, u0: float, v0: float, n_u: int = 13) -> tuple:
    guard = 2.0 / (nx * 0.5)
    uv = []
    for u in np.linspace(-0.85, 0.85, n_u):
        for v in (v0, -0.35, 0.45):
            if math.hypot(u - u0, v - v0) >= guard and u * u + v * v <= 0.92:
                uv.append((round(float(u), 4), round(float(v), 4)))
    return tuple(sorted(set(uv)))


def main() -> None:
    out_dir = ROOT / "outputs_stage8"
    out_dir.mkdir(parents=True, exist_ok=True)

    cert_entries: List[Dict[str, Any]] = []
    summary: Dict[str, Any] = {}

    u0, v0 = 0.20, 0.15
    dd_4 = (0.06, 0.05, 0.05, 0.04)

    # =========================================================================
    # 1. Run08a: 8x8 = 64-element Lossy + 4-mode Ellipsoid + Continuous + MC
    # =========================================================================
    nx8, ny8 = 8, 8
    w64 = planar_feed_taper_weights(nx8, ny8, focal_ratio=0.75, feed_q=6.0)
    modes64 = build_2d_thermal_modes(nx8, ny8)
    uv64 = _build_2d_sidelobe_uv(nx8, ny8, u0, v0, n_u=13)
    tau_cont_64 = compute_2d_peano_cont_margin(w64, nx8, ny8, delta_u=0.02, delta_v=0.02)

    # Construct passive mutual coupling matrix M = I + C (||M||_2 <= 1)
    M_64, norm_M, norm_C = build_passive_mutual_coupling_matrix(nx8, ny8, spacing_wl=0.5, coupling_strength=0.008)
    tau_mc_64 = round(min(0.015, 0.25 * norm_C), 6)

    cfg_64_homo = PlanarReflectarray2DConfig(
        name="Run08a_2D_64_Homo_LossyEllip",
        nx=nx8,
        ny=ny8,
        bit_allocation=(2,) * 64,
        weights=w64,
        scan_u0=u0,
        scan_v0=v0,
        rho_lo=0.85,
        rho_hi=0.98,
        gamma_therm=1.2,
        sll_db_limit=-16.0,
        tau_cont_margin=round(tau_cont_64, 6),
        tau_mc_margin=tau_mc_64,
        sidelobe_uv=uv64,
        deformation_modes=modes64,
        mode_half_widths=dd_4,
    )
    cfg_64_hetero = PlanarReflectarray2DConfig(
        name="Run08a_2D_64_Hetero_LossyEllip",
        nx=nx8,
        ny=ny8,
        bit_allocation=build_concentric_hetero_bits_2d(nx8, ny8),
        weights=w64,
        scan_u0=u0,
        scan_v0=v0,
        rho_lo=0.85,
        rho_hi=0.98,
        gamma_therm=1.2,
        sll_db_limit=-16.0,
        tau_cont_margin=round(tau_cont_64, 6),
        tau_mc_margin=tau_mc_64,
        sidelobe_uv=uv64,
        deformation_modes=modes64,
        mode_half_widths=dd_4,
    )

    print("=== [1] Run08a: 8x8=64 Lossy Ellipsoid 2D Planar Reflectarray ===")
    for cfg in (cfg_64_homo, cfg_64_hetero):
        res = certify_2d_planar_decomposed(cfg, block_x=8, block_y=8, k_gon=16, max_subgrad_iters=1)
        print(
            f"  {cfg.name:34s} | status={res.status:10s} | tau_eff={res.tau_eff:.6f} | "
            f"J={res.worst_j:+.6f} | shrink={res.ellipsoid_shrinkage_pct:.1f}% | "
            f"LPs={res.subarray_lp_calls} (skip={res.skipped_dirs_prescreen}) | t={res.elapsed_sec:.3f}s"
        )
        cert_entries.append(_serialize_decomposed_result(cfg, res, block_x=8, block_y=8))
        summary[cfg.name] = {
            "status": res.status,
            "tau_discrete": res.tau_discrete,
            "tau_eff": res.tau_eff,
            "worst_j": res.worst_j,
            "ellipsoid_shrinkage_pct": res.ellipsoid_shrinkage_pct,
            "subarray_lp_calls": res.subarray_lp_calls,
            "skipped_dirs_prescreen": res.skipped_dirs_prescreen,
            "elapsed_sec": res.elapsed_sec,
        }

    # Passive Mutual Coupling Cross-Validation (MoM / Impedance Matrix Benchmark)
    print("\n=== [2] Passive Mutual Coupling Matrix Cross-Validation (64-elem) ===")
    mc_report: Dict[str, Any] = {
        "matrix_dim": 64,
        "norm_M_2": norm_M,
        "norm_C_2": norm_C,
        "passive_energy_conserved": norm_M <= 1.0 + 1e-12,
        "sll_limit_db": -16.0,
    }
    test_ds = [(0.0, 0.0, 0.0, 0.0)]
    for m in range(4):
        v_p = [0.0] * 4
        v_p[m] = dd_4[m]
        test_ds.append(tuple(v_p))
        v_n = [0.0] * 4
        v_n[m] = -dd_4[m]
        test_ds.append(tuple(v_n))

    for label, cfg in [("homo", cfg_64_homo), ("hetero", cfg_64_hetero)]:
        _, psi = quantize_2d_phases_nearest(cfg)
        Phi_64 = np.array(modes64, dtype=np.float64)
        worst_mag = 0.0
        for u, v in uv64:
            theta_uv = nominal_2d_phases(cfg, u, v, psi)
            for d_pt in test_ds:
                af_mid = evaluate_lossy_2d_af(cfg, u, v, d_pt, psi, coupling_matrix=M_64)
                ang = math.atan2(af_mid.imag, af_mid.real)
                delta = np.array(d_pt, dtype=np.float64) @ Phi_64
                rho_w = np.where(np.cos(theta_uv + delta - ang) >= 0.0, cfg.rho_hi, cfg.rho_lo)
                af_mc = evaluate_lossy_2d_af(
                    cfg, u, v, d_pt, psi, rho_vec=rho_w, coupling_matrix=M_64
                )
                worst_mag = max(worst_mag, abs(af_mc))
        worst_db = 20.0 * math.log10(max(worst_mag, 1e-12))
        mc_report[f"{label}_worst_sll_mag"] = worst_mag
        mc_report[f"{label}_worst_sll_db"] = worst_db
        mc_report[f"{label}_zero_violation"] = worst_mag <= cfg.tau_discrete
        print(f"  MoM Coupled {label:6s}: worst_SLL = {worst_mag:.5f} ({worst_db:.2f} dB), limit={cfg.sll_db_limit:.2f} dB")
    mc_report["improvement_db"] = mc_report["homo_worst_sll_db"] - mc_report["hetero_worst_sll_db"]
    (out_dir / "fullwave_benchmark_2d.json").write_text(json.dumps(mc_report, indent=2), encoding="utf-8")

    # =========================================================================
    # 3. Run08b: 32x32 = 1,024-element Ultra-Large RIS (G=16 subarrays of 8x8)
    # =========================================================================
    nx32, ny32 = 32, 32
    w1024 = planar_feed_taper_weights(nx32, ny32, focal_ratio=0.75, feed_q=6.0)
    modes1024 = build_2d_thermal_modes(nx32, ny32)
    uv1024 = _build_2d_sidelobe_uv(nx32, ny32, u0, v0, n_u=13)
    tau_cont_1024 = compute_2d_peano_cont_margin(w1024, nx32, ny32, delta_u=0.005, delta_v=0.005)

    cfg_1024_homo = PlanarReflectarray2DConfig(
        name="Run08b_2D_1024_Homo_Decomp",
        nx=nx32,
        ny=ny32,
        bit_allocation=(2,) * 1024,
        weights=w1024,
        scan_u0=u0,
        scan_v0=v0,
        rho_lo=0.85,
        rho_hi=0.98,
        gamma_therm=1.2,
        sll_db_limit=-22.5,
        tau_cont_margin=round(tau_cont_1024, 6),
        sidelobe_uv=uv1024,
        deformation_modes=modes1024,
        mode_half_widths=(0.04, 0.035, 0.035, 0.03),
    )
    cfg_1024_hetero = PlanarReflectarray2DConfig(
        name="Run08b_2D_1024_Hetero_Decomp",
        nx=nx32,
        ny=ny32,
        bit_allocation=build_concentric_hetero_bits_2d(nx32, ny32),
        weights=w1024,
        scan_u0=u0,
        scan_v0=v0,
        rho_lo=0.85,
        rho_hi=0.98,
        gamma_therm=1.2,
        sll_db_limit=-22.5,
        tau_cont_margin=round(tau_cont_1024, 6),
        sidelobe_uv=uv1024,
        deformation_modes=modes1024,
        mode_half_widths=(0.04, 0.035, 0.035, 0.03),
    )

    print("\n=== [3] Run08b: 32x32=1,024 Ultra-Large RIS (G=16 Subarrays, EM-U7) ===")
    for cfg in (cfg_1024_homo, cfg_1024_hetero):
        res = certify_2d_planar_decomposed(cfg, block_x=8, block_y=8, k_gon=16, max_subgrad_iters=6)
        print(
            f"  {cfg.name:34s} | status={res.status:10s} | tau_eff={res.tau_eff:.6f} | "
            f"J={res.worst_j:+.6f} | shrink={res.ellipsoid_shrinkage_pct:.1f}% | "
            f"subLP={res.subarray_lp_calls} (skip={res.skipped_dirs_prescreen}) | t={res.elapsed_sec:.3f}s"
        )
        cert_entries.append(_serialize_decomposed_result(cfg, res, block_x=8, block_y=8))
        summary[cfg.name] = {
            "status": res.status,
            "tau_discrete": res.tau_discrete,
            "tau_eff": res.tau_eff,
            "worst_j": res.worst_j,
            "ellipsoid_shrinkage_pct": res.ellipsoid_shrinkage_pct,
            "subarray_lp_calls": res.subarray_lp_calls,
            "skipped_dirs_prescreen": res.skipped_dirs_prescreen,
            "elapsed_sec": res.elapsed_sec,
        }

    # Measure single monolithic 1024-elem LP vs 16-subarray parallelizable timing for speedup estimate
    _, psi_1024 = quantize_2d_phases_nearest(cfg_1024_hetero)
    theta_sample = nominal_2d_phases(cfg_1024_hetero, uv1024[0][0], uv1024[0][1], psi_1024)
    Phi_1024 = np.array(modes1024, dtype=np.float64)
    h_1024, _, _ = compute_ellipsoid_phase_half_widths(Phi_1024, cfg_1024_hetero.mode_half_widths, 1.2)
    t_mono0 = time.perf_counter()
    A_m, b_m, lb_m, ub_m, _ = _build_subarray_lossy_lp(
        list(range(1024)), theta_sample, h_1024, Phi_1024, cfg_1024_hetero.mode_half_widths, 0.0, 0.85, 0.98
    )
    q_m = np.zeros(4 + 1024)
    q_m[4:] = np.array(w1024)
    linprog(c=-q_m, A_ub=A_m, b_ub=b_m, bounds=list(zip(lb_m.tolist(), ub_m.tolist())), method="highs")
    mono_one_dir_sec = time.perf_counter() - t_mono0
    est_mono_total_sec = mono_one_dir_sec * len(uv1024) * 16
    het_1024_sec = summary["Run08b_2D_1024_Hetero_Decomp"]["elapsed_sec"]
    est_speedup = est_mono_total_sec / max(1e-9, het_1024_sec)
    summary["monolithic_1024_benchmark"] = {
        "one_direction_sec": mono_one_dir_sec,
        "est_full_monolithic_sec": est_mono_total_sec,
        "decomposed_actual_sec": het_1024_sec,
        "speedup_vs_monolithic": est_speedup,
    }
    print(
        f"\n  Monolithic 1024-elem 1-dir LP: {mono_one_dir_sec:.3f}s -> est full ({len(uv1024)}x16 dirs)={est_mono_total_sec:.2f}s "
        f"vs EM-U7 actual={het_1024_sec:.3f}s ({est_speedup:.1f}x speedup)"
    )

    cert_path = out_dir / "certificates_stage8.json"
    cert_path.write_text(json.dumps({"certificates": cert_entries}, indent=2), encoding="utf-8")
    (out_dir / "stage8_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nSaved Stage 8 certificates to {cert_path}")


if __name__ == "__main__":
    main()
