# Empirical Results, Simulation Protocol & Negative Findings (`docs/RESULTS.md`)

**Project**: Project 63 — Reconfigurable Reflectarray (RIS) Deterministic Certification & Mixed-Precision Co-Design  
**Source Commit**: `f67b1a090c08ba6de34fc3bf8b47f58757d87f4f` (`v1.0-tsp-freeze`)  
**Companion Single-Source Data Guides**: See `docs/FIGURES_DATA_GUIDE.md` (5 CSV schemas & panel mappings), `outputs_final_paper/FINAL_PAPER_REPORT.md` (Stage 9 unified table), and `outputs_final_paper/TSP_POLISH_REPORT.md` (TSP-Polish ablation & tamper audit).

---

## 1. Experimental Nature & Protocol Disclosure

- **Modality**: **100% analytical/numerical Python simulation** (`numpy`, `scipy` HiGHS, and pure-stdlib `fractions.Fraction` verification).
- **Explicit Exclusion**: **No** full-wave electromagnetic simulations (HFSS / CST / FEKO) and **no** physical hardware or anechoic chamber measurements were performed in this project. Mutual coupling cross-validation uses explicit passive complex matrices $\mathbf{M}_{64}$ and $\mathbf{M}_{1024}$ satisfying $\|\mathbf{M}\|_2 \le 1$ (`src/lossy_ellipsoid_hull.py:build_passive_mutual_coupling_matrix`, `benchmarks/run_stage9_final_paper.py:_build_banded_passive_mc_1024`).
- **Baseline Fairness & Seeds**:
  - `Fig3` 16-element / 32-bit comparison (`benchmarks/run_stage9_final_paper.py`): `EM-CGR`, `NSGA-II + 200 MC` (`seed=42`, population/generations fixed in `_run_nsga2_mc_baseline`), and `Robust SOCP + Rounding` (`_run_robust_socp_rounding_baseline`) all share the exact same 16-element array, $F/D=0.75, q=6$ horn taper, 32-bit total budget, `-14.0 dB` SLL target, and identical adversarial worst-case evaluator (`_adversarial_worst_sll_16`).
  - `Fig2` 8-element tightness (`benchmarks/run_patch_p0_benchmarks.py`): Ground-truth physical worst-case SLL (`-14.282 dB`) is computed by global non-convex `scipy.optimize.differential_evolution` (`global_nonconvex_worst_sll_db`).
  - `Fig5` 200-step orbital thermal shock (`benchmarks/run_tsp_polish.py`, `src/online_probe_compensator.py`): Deterministic 200-step modal thermal trajectory (`steps 1–150` normal $\sigma = 0.02\text{ rad}$, `steps 151–200` occluded $\sigma = 0.25\text{ rad}$).
- **Statistical Intervals**: Deterministic worst-case certificates are point-wise mathematical upper bounds (not stochastic sample means), so no confidence intervals apply to certified bounds. Empirical Monte Carlo violation counts (`0%` for `EM-CGR`, `50/50` abstention trigger on occluded steps) are exact deterministic counts over the tested instances.

---

## 2. Claim-by-Claim Empirical Summary (Linked to `docs/evidence/claim_evidence_index.json`)

| Claim ID | Core Claim | Supporting Result (Primary Evidence) | Status & Scope Boundary |
| :---: | :--- | :--- | :--- |
| `C1` | Same-budget heterogeneous bit ladders (`EM-CGR`) strictly outperform homogeneous `16×2-bit` & standard baselines under modal deformation | `EM-CGR` (16-elem/32-bit): certified **`-14.678 dB`**, physical worst **`-14.824 dB`** (`SEPARATED`, `0.178 s`); `NSGA-II + 200 MC` breaks at **`-12.983 dB`**, `SOCP + Round` breaks at **`-11.615 dB`** (`COLLISION`). Source: `outputs_final_paper/paper_plot_data/fig3_adversarial_baselines.csv`. | `SUPPORTED_IN_SIMULATION` (1D 16-elem analytical model) |
| `C2` | Correlation-preserving Joint SLL + inflection-split lossy hull achieves sub-0.2 dB tightness vs. global non-convex optimum | 8-elem/16-bit: Joint SLL certified **`-14.131 dB`** vs. `differential_evolution` **`-14.282 dB`** (**`0.151 dB`** gap, `-85.1%` vs. `1.016 dB` independent bound; `+64.6%` lossy hull gain). Source: `fig4_tightness_and_scaling.csv`. | `SUPPORTED_IN_SIMULATION` (8-elem; exact global optimum on larger $N$ intractable) |
| `C3` | Subarray weak dual decomposition (`EM-U7`) certifies $32\times 32 = 1,024$-element lossy 2D RIS in `< 1 s` with `< 0.5 dB` adversarial gap | `4 × 256` subarrays + $\Delta u = 0.002$: certified **`-20.748 dB`** vs. adversarial physical worst **`-21.158 dB`** (**`0.410 dB`** gap, **`0.852 s`**, `61×` speedup vs. monolithic); `16 × 64`: `-20.689 dB` (`0.469 dB` gap, `0.873 s`). Source: `fig4_tightness_and_scaling.csv`, `TSP_POLISH_REPORT.md`. | `SUPPORTED_IN_SIMULATION` (passive coupling bound, not HFSS) |
| `C4` | `EM-CGR` achieves bounded global optimality gap via Master MILP lower bound + certified upper bound | 16-elem/32-bit: $L_{\text{design}} = 0.10812$, $U_{\text{design}} = 0.11886$, **`OptGap = 9.03%`**, verdict `SAFE` in 2 CEGIS iterations (`12.112 s`). Source: `TSP_POLISH_REPORT.md` (`RunP2`). | `SUPPORTED_PER_INSTANCE` (not general asymptotic 0% proof) |
| `C5` | Online sparse perimeter probes (`EM-U8`, $K=8$ on 1,024-elem) shrink posterior deformation by `>80%` in `< 0.1 ms` | Normal ($\sigma = 0.02\text{ rad}$): `0.150 -> 0.02333 rad` (**`-84.4%`**) in **`0.087 ms`**, real worst SLL **`-32.130 dB`** (`COMPENSATED`). Source: `fig5_online_probe_trajectory.csv`. | `SUPPORTED_IN_SIMULATION` (bounded $L_\infty$ probe noise model) |
| `C6` | Probe occlusion triggers `SAFE_ABSTENTION` and certified degraded transmit power backoff preserving absolute sidelobe mask | Occluded ($\sigma = 0.25\text{ rad}$, steps 151–200): `50/50` `SAFE_ABSTENTION` in **`0.013 ms`**, engages $\alpha_{\text{pwr}} = 0.6640$ (`-1.78 dB`), absolute sidelobe **`-39.06 dB`** ($\le -20.0\text{ dB}$ mask). Source: `fig5_online_probe_trajectory.csv`. | `SUPPORTED_IN_SIMULATION` (sacrifices `-1.78 dB` EIRP) |
| `C7` | Pure-stdlib rational verifier (`src/verify_em.py`) eliminates float64 "False Safe" bugs and blocks adversarial certificate tampering | `verify_final_audit.log`: **`ALL PASS`** on `certificates_stage9_lite.json` (`3.842 s`, max rational discrepancy `7.63e-17`); `tamper_audit.log` & `tests/test_tamper_resistance.py`: **6/6 (100%)** tamper attacks strictly `REJECT`ed. | `VERIFIED_LOCALLY` (`unittest` + `verify_em.py`) |
| `C8` | High-frequency strong deformation induces a structural 1-bit allocation phase transition around $\delta_{\text{crit}} = 0.2568\text{ rad}$ | Sweep in `outputs_final_paper/paper_plot_data/fig2_phase_transition_sweep.csv` shows discrete bit-share jump across $\delta_{\text{crit}} = 0.2568\text{ rad}$. | `SUPPORTED_IN_SIMULATION` (1D analytical sweep) |

---

## 3. Negative Results, Failure Diagnoses & Counterexamples (Preserved Honestly)

1. **The `9.138 dB` Gap Diagnosis (Random vs. Adversarial Loss Blind Spot)**:
   - In Stage 9 (`FINAL_PAPER_REPORT.md`), comparing the 1,024-element worst-case certificate (`-20.021 dB`) against random i.i.d. loss sampling (`-29.159 dB`) produced an alarming apparent gap of `9.138 dB`.
   - `TSP-Polish` (`RunP1`) proved that `8.00 dB` of that gap was an **invalid comparison blind spot**: random i.i.d. $\rho_n$ cancels as $O(1/\sqrt{N})$, whereas coherent adversarial $\rho_n \in [0.85, 0.98]$ actually reaches **`-21.158 dB`**. The remaining `0.73 dB` came from coarse $\Delta u = 0.005$ Peano deduction (`0.006400`) and `16 × 64` subarray weak duality, which tightened to **`0.410 dB`** with $\Delta u = 0.002$ and `4 × 256` subarrays.
2. **Initial `SAFE_ABSTENTION` Vulnerability (Fixed in TSP-Polish)**:
   - Prior to `TSP-Polish`, `SAFE_ABSTENTION` simply reverted to the static uncompensated codebook, which could violate the nominal SLL mask under large thermal shock. `RunP3` fixed this by introducing certified transmit power backoff $\alpha_{\text{pwr}} = 0.6640$ (`-1.78 dB`), explicitly trading EIRP for absolute sidelobe compliance.
3. **Homogeneous `16×2-bit` Failure**:
   - Under the 32-bit budget and modal deformation, homogeneous `16×2-bit` designs fail certification with concrete nonlinear `COLLISION` witnesses.
4. **DOA No-Go Exclusion**:
   - An earlier exploratory DOA No-Go claim was dropped from the main theorem set; only the aperture CRLB proxy trade-off remains in `fig1_doa_gain_pareto.csv`.

---

## 4. Separation of Completed Results vs. Planned Manuscript Storyline

- **Completed & Frozen in This Snapshot**: All 12 `src/*.py` modules, 4 `benchmarks/*.py` scripts, 2 `tests/*.py` suites, 5 publication CSV datasets (`outputs_final_paper/paper_plot_data/`), lightweight verifiable certificate bundle (`certificates_stage9_lite.json`), and audit logs (`verify_final_audit.log`, `tamper_audit.log`).
- **Planned / Not Yet Completed (Do NOT Treat as Completed)**:
  - Drafting and compiling the IEEE TSP LaTeX manuscript (`.tex` / `.pdf`) and rendering final vector figures from the 5 CSVs.
  - Full-wave EM validation (HFSS/CST) or hardware prototype measurements (explicitly out of scope for `v1.0-tsp-freeze`, potential future extension or revision response).
  - Independent third-party reproduction on Linux/macOS (all runs so far executed on Windows).
