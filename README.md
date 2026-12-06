# Exact Deterministic Certification & Mixed-Precision Co-Design for Deformed Reconfigurable Reflectarrays (RIS)

[![Release](https://img.shields.io/badge/release-v1.0--tsp--freeze-blue)]()
[![Audit](https://img.shields.io/badge/verify__em.py-ALL%20PASS%20(6%2F6%20Tamper%20Blocked)-brightgreen)]()

This repository contains the frozen, proof-carrying artifact package (**`v1.0-tsp-freeze`**) accompanying our IEEE TSP submission on **deterministic complex-domain beam certification, heterogeneous bit-ladder co-design (EM-CGR), large-scale subarray weak dual decomposition (EM-U7), and online sparse calibration probe compensation (EM-U8)** for discrete-quantized, physically deformed 1D/2D reconfigurable reflectarrays (RIS).

## Key Empirical Highlights (Unified Patch-P0 Engine)

- **Same-Budget Heterogeneous Irreplaceability**: Under identical 32-bit budgets and modal surface ripples, homogeneous `16×2-bit` arrays fail with strict nonlinear `COLLISION` witnesses, while heterogeneous ladders (`EM-CGR`, global optimality gap `9.03%`) are certified `SEPARATED` (`-14.678 dB` certified vs `-14.824 dB` physical worst-case, **0% violation**; `NSGA-II + 200 MC` breaks at `-12.983 dB`, `Robust SOCP + Rounding` breaks at `-11.615 dB`).
- **Sub-0.16 dB Tightness Gap**: Correlation-preserving Joint Mainlobe-Sidelobe certification with inflection-split lossy annular hulls (`+64.6%` tightness gain) achieves a **`0.151 dB`** gap against global non-convex `differential_evolution` on 8-element arrays (vs `1.016 dB` for independent bounds).
- **1,024-Element ($32 \times 32$) Ultra-Large 2D RIS Certification in `< 0.9 s`**: Subarray weak dual decomposition (`EM-U7`) certifies 1,024-element lossy ($\rho \in [0.85, 0.98]$), 4-mode thermoelastic-ellipsoid ($\gamma_{\text{therm}} = 1.2$) planar arrays in **`0.852 s`** (`4 × 256` subarrays, **`-20.748 dB`** certified vs `-21.158 dB` adversarial physical worst-case, **`0.410 dB` gap**).
- **Sub-Millisecond Online Probe Compensation & Certified Degraded Mode (`EM-U8`)**: Using only $K=8$ perimeter probes on a 1,024-element RIS, normal noise ($\sigma = 0.02\text{ rad}$) shrinks residual deformation by **`84.4%`** (`0.150 -> 0.02333 rad`) in **`0.087 ms`**; probe occlusion ($\sigma = 0.25\text{ rad}$) triggers `SAFE_ABSTENTION` in **`0.013 ms`** and engages certified power backoff $\alpha_{\text{pwr}} = 0.6640$ (`-1.78 dB`).
- **Zero-Tolerance Pure-Stdlib Rational Verifier (`src/verify_em.py`)**: Depends only on Python's standard library (`fractions`, `json`, `math`, `hashlib`), enforces exact outward rounding, inscribed-circle contraction $\cos(\pi/K)$, and exact zero-sum $\sum \boldsymbol{\nu}_g = \mathbf{0}$, and blocks **6/6 (100%)** adversarial certificate tampering attacks.

## Quick Verification (Standalone, < 5 Seconds)

```bash
pip install -r requirements.txt

# 1. Run 6/6 negative tamper-resistance audit against verify_em.py
python -m unittest tests/test_tamper_resistance.py

# 2. Run pure-stdlib exact rational audit on the bundled final certificates
python src/verify_em.py outputs_final_paper/certificates_stage9_lite.json outputs_final_paper/verify_final_audit.log
```

## Repository Layout

- `src/` — Frozen certification, co-design, subarray decomposition, online probe compensation, and pure-stdlib verifier modules.
- `benchmarks/` — Reproducible benchmark scripts (`run_stage8_2d_benchmarks.py`, `run_patch_p0_benchmarks.py`, `run_stage9_final_paper.py`, `run_tsp_polish.py`).
- `tests/` — Negative tamper-resistance test suite (`test_tamper_resistance.py`).
- `docs/` — Collaborator & writing handoff documentation (`AI_WRITING_HANDOFF.md`, `FIGURES_DATA_GUIDE.md`, `REVIEWER_DEFENSE_QA.md`).
- `outputs_final_paper/` — Final audit logs, reports, lightweight verifiable certificate bundle, and `paper_plot_data/` (5 publication CSVs + `FINAL_PROJECT_MANIFEST.json`).
