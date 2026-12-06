# Publication Figures & CSV Data Guide (`FIGURES_DATA_GUIDE.md`)

All 5 publication-ready CSV datasets are located in `outputs_final_paper/paper_plot_data/` and indexed with SHA-256 checksums in `FINAL_PROJECT_MANIFEST.json`.

---

## 1. `fig1_doa_gain_pareto.csv` — Mainlobe Gain Retention vs. DOA Resolution Pareto Frontier
- **Columns**: `total_bits`, `hetero_mainlobe_retention`, `hetero_doa_crlb_deg`, `homo_mainlobe_retention`, `homo_doa_crlb_deg`
- **Units**: `total_bits` (bits), `*_mainlobe_retention` (dimensionless ratio in $[0, 1]$), `*_doa_crlb_deg` (degrees)
- **Plotting Recommendation**: Dual-curve Pareto scatter+line plot (`x = doa_crlb_deg`, `y = mainlobe_retention`) annotated with budget callouts (`B = 16, 24, 32, 48, 64` bits) demonstrating strict Pareto dominance of Tier-0 DP heterogeneous ladders over homogeneous allocations.

## 2. `fig2_phase_transition_sweep.csv` — High-Frequency Strong-Deformation 1-Bit Phase Transition
- **Columns**: `deformation_amp_rad`, `delta_crit_ref_rad`, `frac_0bit`, `frac_1bit`, `frac_2bit`, `frac_4bit`, `max_mainlobe_gain`
- **Units**: `deformation_amp_rad` (rad), `frac_*bit` (array element fraction in $[0, 1]$)
- **Key Annotation**: Vertical dashed reference line at $\delta_{\text{crit}} = 0.2568\text{ rad}$ (`delta_crit_ref_rad`), highlighting the structural reallocation jump in 1-bit / 2-bit / 4-bit shares under strong thermal deformation.

## 3. `fig3_adversarial_baselines.csv` — Adversarial Worst-Case Radiation Pattern Comparison (16-elem, 32-bit)
- **Columns**: `u_sin_theta`, `nsga2_worst_af_db`, `socp_round_worst_af_db`, `emcgr_ours_worst_af_db`, `sll_limit_db`
- **Units**: `u_sin_theta` ($\sin\theta \in [-0.95, 0.95]$), `*_db` (dB normalized to nominal mainlobe)
- **Key Annotations**: Horizontal red dashed SLL mask at `-14.0 dB`; highlight red violation markers where `NSGA-II (200 MC)` breaches `-12.983 dB` and `Robust SOCP + Rounding` breaches `-11.615 dB`, while `EM-CGR (Ours)` stays strictly below `-14.824 dB` (certified `-14.678 dB`).

## 4. `fig4_tightness_and_scaling.csv` — Tightness Gap & 1,024-Element Subarray Scaling (TSP-Polish Updated)
- **Columns**: `n_elements`, `method`, `sll_bound_db`, `true_sll_db`, `gap_db`, `cert_time_sec`, `speedup_vs_monolithic`
- **Units**: `*_db` (dB), `cert_time_sec` (s), `speedup_vs_monolithic` (×)
- **Key Annotations**:
  - Left subplot (8-elem Tightness): bar comparison of `Independent_Bound` (`1.016 dB` gap) vs `Joint_SLL_PatchP0` (**`0.151 dB` gap**, `-85.1%`).
  - Right subplot (Scaling up to $N = 1,024$): log-scale runtime (`0.852 s` for `4 × 256`, `0.873 s` for `16 × 64`) and tightened adversarial certification gap (**`0.410 dB`** for `4 × 256`, **`0.469 dB`** for `16 × 64`, `61×` speedup vs monolithic).

## 5. `fig5_online_probe_trajectory.csv` — 200-Step Orbital Thermal Shock & Certified Degraded Mode (TSP-Polish Updated)
- **Columns**: `step`, `regime`, `sigma_probe_rad`, `d0_true_rad`, `d1_true_rad`, `d2_true_rad`, `max_est_err_rad`, `max_post_half_width_rad`, `crit_half_width_rad`, `controller_status`, `power_backoff_alpha`, `sll_or_degraded_abs_db`, `online_latency_ms`
- **Units**: `*_rad` (rad), `power_backoff_alpha` (linear power ratio in $(0, 1]$), `sll_or_degraded_abs_db` (dB), `online_latency_ms` (ms)
- **Key Annotations**:
  - Shaded red region for `step = 151..200` (`OCCLUDED_DEGRADED`, $\sigma_{\text{probe}} = 0.25\text{ rad}$).
  - Top panel: `max_post_half_width_rad` stays at `0.02333 rad <= 0.040 rad` during steps 1–150 (`84.4%` shrinkage from `0.150 rad`), then jumps above threshold at step 151 triggering `SAFE_ABSTENTION`.
  - Bottom panel: `power_backoff_alpha` drops cleanly from `1.000` to **`0.6640` (`-1.78 dB`)** at step 151, holding absolute radiated sidelobe strictly below `-20.0 dB` (`-39.06 dB` worst-case).
