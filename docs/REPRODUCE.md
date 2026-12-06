# Environment & Reproduction Guide (`docs/REPRODUCE.md`)

**Project**: Project 63 — Reconfigurable Reflectarray (RIS) Deterministic Certification & Mixed-Precision Co-Design  
**Source Commit**: `f67b1a090c08ba6de34fc3bf8b47f58757d87f4f` (`v1.0-tsp-freeze`)

---

## 1. Recorded Reference Environment

| Component | Verified Reference Version | Notes |
| :--- | :--- | :--- |
| Operating System | Windows (PowerShell) | Linux/macOS not yet independently tested (`UNKNOWN` cross-OS status) |
| Python | `3.12.10` (`python`, not `python3` alias) | `src/verify_em.py` requires **Python stdlib only** (`>=3.10` compatible) |
| `numpy` | `2.5.4` (constraint in `requirements.txt`: `>=1.26.0`) | Used by `src/*.py` front-end solvers and `benchmarks/*.py` |
| `scipy` | `1.18.1` (constraint in `requirements.txt`: `>=1.12.0`) | Provides HiGHS LP/MILP (`scipy.optimize.linprog`, `milp`) and `differential_evolution` |
| Hardware / GPU | CPU-only (no GPU required) | All lightweight checks finish in `< 5 s`; full benchmarks run on CPU |

---

## 2. Lightweight Verification (Recommended First Check, `< 5 s`)

These commands verify the frozen certificate bundle, the 6/6 tamper-resistance suite, and the EM-T Stage 1 theory benchmarks without re-running long optimization sweeps:

```powershell
# 1. Install dependencies (only numpy + scipy; verify_em.py needs zero third-party packages)
pip install -r requirements.txt

# 2. Run all unit & negative tamper-resistance tests (4 tests, ~0.8 s)
python -m unittest discover -s tests -v

# 3. Run pure-stdlib exact rational audit on the bundled final certificate (3.1–3.9 s)
python src/verify_em.py outputs_final_paper/certificates_stage9_lite.json outputs_final_paper/verify_final_audit.log
```

**Expected Verified Outputs**:
- `unittest`: `Ran 4 tests ... OK` (covers `test_tamper_resistance.py` 6/6 attack rejections + `test_em_theory_benchmarks.py` perfect-null rational counterexample, Tier-0 DP, and rotated hull).
- `verify_em.py`: Exit code `0`, writes `FINAL VERDICT: ALL PASS` to `outputs_final_paper/verify_final_audit.log` (609 checked items including 129 zero-sum dual sets; max rational online-posterior discrepancy `7.63e-17`).

---

## 3. Full Benchmark Reproduction Scripts (`benchmarks/`)

> **Note**: The scripts below regenerate CSVs, certificate JSONs, and reports from scratch. They require `numpy` + `scipy` and are **not** required merely to audit the frozen `outputs_final_paper/` artifacts.

| Execution Order | Script Path | Purpose & Key Outputs | Approximate CPU Time |
| :---: | :--- | :--- | :---: |
| 1 | `benchmarks/run_stage8_2d_benchmarks.py` | 2D lossy ellipsoid + `EM-U7` subarray dual decomposition benchmarks ($8\times 8$ and $32\times 32$) | ~20–40 s |
| 2 | `benchmarks/run_patch_p0_benchmarks.py` | Inflection-split lossy hull (`+64.6%`), 8-elem Joint SLL tightness (`0.151 dB` vs. `differential_evolution`), 64/1024-elem joint certs | ~30–60 s |
| 3 | `benchmarks/run_stage9_final_paper.py` | Unified `Patch-P0` baseline duel (`EM-CGR` vs. `NSGA-II` vs. `SOCP-Round`), `EM-U8` 200-step probe loop, 5 publication CSVs, `certificates_stage9_lite.json` | ~15–30 s |
| 4 | `benchmarks/run_tsp_polish.py` | 1,024-elem gap tightening (`0.410 dB`, `4×256`), `EM-CGR` global `OptGap` (`9.03%`), certified degraded mode ($\alpha_{\text{pwr}}=0.6640$), 6/6 tamper audit | ~20–40 s |

**Re-verification Scope**:
- In this repository (`release_repo_63/`), lightweight checks (`unittest` + `verify_em.py` on `certificates_stage9_lite.json`) were directly executed and verified.
- Full benchmark outputs (`outputs_final_paper/paper_plot_data/*.csv`, `certificates_stage9_lite.json`, `FINAL_PAPER_REPORT.md`, `TSP_POLISH_REPORT.md`) were produced in the frozen source workspace (`em_reflectarray_cert`) and copied verbatim with verified SHA-256 checksums.

---

## 4. External Dependencies, Large Excluded Artifacts & Known Unknowns

- **External Packages**: Only `numpy` (BSD-3-Clause) and `scipy` (BSD-3-Clause, bundling HiGHS MIT). No external datasets, no proprietary EM software, no Git LFS objects, no git submodules, and no API keys/credentials are required.
- **Large Historical Certificate JSONs Excluded from GitHub**: Full Stage 8 (~58 MB) and Patch-P0 (~18 MB) raw certificate dumps are excluded to keep the GitHub repository lightweight (`< 1.5 MB`). They can be regenerated locally by running `benchmarks/run_stage8_2d_benchmarks.py` and `benchmarks/run_patch_p0_benchmarks.py`, while `outputs_final_paper/certificates_stage9_lite.json` (859.6 KB) is bundled directly for immediate standalone rational auditing.
- **Known Unknowns**:
  - Cross-platform floating-point determinism (minor last-ulp HiGHS pivot differences on Linux/macOS) has not been tested; however, because `verify_em.py` uses exact `fractions.Fraction`, any verified certificate remains 100% platform-independent in soundness.
  - Exact wall-clock runtimes (`0.852 s`, `0.087 ms`, etc.) depend on single-core CPU frequency and Python/SciPy versions.
