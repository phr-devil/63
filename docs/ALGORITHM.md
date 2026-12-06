# Algorithms, Architecture & Code Mapping (`docs/ALGORITHM.md`)

**Project**: Project 63 — Reconfigurable Reflectarray (RIS) Deterministic Certification & Mixed-Precision Co-Design  
**Source Commit**: `f67b1a090c08ba6de34fc3bf8b47f58757d87f4f` (`v1.0-tsp-freeze`)

---

## 1. Two-Layer Proof-Carrying Architecture

To eliminate floating-point "False Safe" bugs from LP/MILP solvers, the codebase strictly decouples **certificate search** from **certificate verification**:

1. **Layer 1 — Fast Float64 Certificate Search (`src/*.py` with `numpy` + `scipy.optimize.milp` / `linprog` HiGHS)**:
   - Builds rotated 1D / inflection-split lossy hulls, solves per-subarray LPs with dual consensus updates, runs branch-and-bound (`em_certifier.py`) or CEGIS co-design (`em_codesign.py`), and exports a self-contained JSON certificate containing dual multipliers (`y`, `nu_g`), affine hull coefficients, and rational-checkable problem metadata.
2. **Layer 2 — Zero-Tolerance Pure-Stdlib Rational Verifier (`src/verify_em.py`)**:
   - Uses **only** Python standard library modules (`fractions.Fraction`, `json`, `math`, `hashlib`).
   - Evaluates trigonometric bounds via fixed-point integer alternating Taylor series (`_cos_sin_small_point`, `cos_sin_interval`) with provably sound outward rounding, checks exact zero-sum $\sum_{g=1}^G \boldsymbol{\nu}_g = \mathbf{0}$, checks inscribed-circle contraction $\cos(\pi/K)$, checks `expected_spec` grid coverage and ellipsoid/lossy parameter integrity, and outputs strict **`PASS` / `REJECT`** verdicts with **zero** floating-point tolerances.

---

## 2. Core Algorithmic Pipelines & Pseudocode

### Pipeline A: Correlation-Preserving Joint SLL + Subarray Dual Certification (`src/joint_sll_certifier.py`)
- **Inputs**: `PlanarReflectarray2DConfig` ($N_x, N_y, d_x, d_y, F/D, q, \rho_{\text{lo}}, \rho_{\text{hi}}, \gamma_{\text{therm}}, \Delta\mathbf{d}, \Phi$), quantized phases $\boldsymbol{\theta} \in \mathbb{R}^N$, mainbeam $\mathbf{u}_0$, sidelobe grid $\mathcal{U}_{\text{SL}}$, polygon order $K$, subarray partition $G \times N_g$, coupling margin $\Delta\tau_{\text{couple}}$, grid steps $(\Delta u, \Delta v)$.
- **Outputs**: `JointSLLCertResult` (`status` $\in \{\text{SEPARATED}, \text{COLLISION}, \text{UNRESOLVED}\}$, certified SLL bound in dB, per-angle/per-direction certificates, solve time).
- **Pseudocode**:
  1. Compute exact element ellipsoid phase half-widths $h_n^{\text{ellip}}$ (`compute_ellipsoid_phase_half_widths`) and 2nd-order Peano margin $\Delta\tau_{\text{cont}}$ (`compute_2d_peano_cont_margin`).
  2. Compute contracted ratio $\rho_{\text{eff}} = \rho_{\text{SL}} \cos(\pi/K)$ and bilateral margin $\Delta_{\text{joint}} = (1 + \rho_{\text{eff}})\Delta\tau_{\text{couple}} + \Delta\tau_{\text{cont}}$.
  3. For each sidelobe cell $\mathbf{u} \in \mathcal{U}_{\text{SL}}$ and polygon direction $\alpha_k$:
     - Combine mainlobe and sidelobe phasors per element: $A_n e^{j\gamma_n} = e^{j(\phi_n^{\text{nom}}(\mathbf{u}) - \alpha_k)} - \rho_{\text{eff}} e^{j(\phi_n^{\text{nom}}(\mathbf{u}_0) - \phi_0)}$ (`_combine_joint_phasors`).
     - Build inflection-split lossy annular upper hull for each element (`build_lossy_annular_hull_1d`).
     - Initialize consensus multipliers $\boldsymbol{\nu}_g^{(0)} = \mathbf{0}$. For $t = 1 \dots T_{\text{dual}}$ (default `6` steps):
       - Solve $G$ independent subarray LPs (`_build_joint_subarray_lp`, HiGHS) to obtain upper bounds $U_g(\boldsymbol{\nu}_g)$ and primal modal solutions $\mathbf{d}_g^*$.
       - Update $\boldsymbol{\nu}_g$ via projected subgradient step toward mean $\bar{\mathbf{d}} = \frac{1}{G}\sum_g \mathbf{d}_g^*$, preserving exact zero-sum $\sum_g \boldsymbol{\nu}_g = \mathbf{0}$.
     - If $\sum_{g=1}^G U_g(\boldsymbol{\nu}_g) + \Delta_{\text{joint}} \le 0$, emit rational-verifiable dual certificate; else probe adversarial witness (`COLLISION`) or mark `UNRESOLVED`.

### Pipeline B: EM-CGR Mixed-Precision Heterogeneous Co-Design (`src/em_codesign.py`)
- **Inputs**: 1D `ReflectarrayConfig` ($N=16$, bit budget $B=32$, allowed bit depths $\{0,1,2,4\}$, target SLL, deformation box).
- **Outputs**: `CEGISResult` (heterogeneous bit allocation $\mathbf{b}$, quantized phases $\boldsymbol{\theta}$, Master MILP global lower bound $L_{\text{design}}$, certified feasible upper bound $U_{\text{design}}$, `opt_gap_pct`, tri-state verdict `SAFE / UNSAFE / UNKNOWN`).
- **Pseudocode**:
  1. **Tier-0 Pruning** (`src/tier0_pruning.py:solve_tier0_mainlobe_dp`): Dynamic programming over $(n, b_{\text{used}})$ to bound mainlobe gain retention vs. bit budget.
  2. **Master MILP** (`solve_master_codesign_milp`, HiGHS): Jointly selects element bit-widths $b_n \in \{0,1,2,4\}$ ($\sum_n b_n \le B$) and discrete phase indices minimizing worst-case sidelobe over the current finite adversarial deformation scenario set $\mathcal{D}^{(t)}$, recording global relaxation lower bound $L_{\text{design}}$ (`compute_master_global_lower_bound`).
  3. **Deterministic Certifier Oracle** (`src/em_certifier.py:certify_reflectarray`): Certifies candidate $(\mathbf{b}, \boldsymbol{\theta})$ over the entire continuous deformation box; if `COLLISION`, adds worst-case witness $\mathbf{d}^*$ to $\mathcal{D}^{(t+1)}$ and repeats; if `SEPARATED`, records $U_{\text{design}}$, computes $\text{OptGap} = (U_{\text{design}} - L_{\text{design}})/U_{\text{design}}$, and terminates with `SAFE`.

### Pipeline C: Online Sparse Probe Compensation & Certified Degraded Mode (`src/online_probe_compensator.py`)
- **Inputs**: $K_p = 8$ perimeter probe readings $\mathbf{y}_t \in \mathbb{R}^8$, noise bound $\sigma_{\text{probe}}$, offline certified residual threshold $\Delta\mathbf{d}^{\text{crit}}$, pre-certified uncompensated bound $U_{\text{uncomp}}^{\text{prior}}$, absolute mask $\tau_{\text{abs}}$.
- **Outputs**: `PosteriorBoxResult` (`status` $\in \{\text{COMPENSATED}, \text{SAFE\_ABSTENTION}\}$, $\hat{\mathbf{d}}$, $\Delta\mathbf{d}^{\text{post}}$, compensated discrete phases or power backoff $\alpha_{\text{pwr}}$).
- **Pseudocode**:
  1. Compute $\hat{\mathbf{d}} = \mathbf{H}_{\text{probe}}^\dagger \mathbf{y}_t$ and $\Delta d_m^{\text{post}} = \sum_{j=1}^8 |(\mathbf{H}_{\text{probe}}^\dagger)_{m,j}|\sigma_{\text{probe}}$ (`compute_posterior_deformation_box`).
  2. If $\max_m (\Delta d_m^{\text{post}} / \Delta d_m^{\text{crit}}) \le 1$: compute nearest discrete phase compensation (`compute_compensated_phases`) and inherit offline certificate (`0.087 ms`).
  3. Else: trigger `SAFE_ABSTENTION` (`0.013 ms`) and engage certified power backoff $\alpha_{\text{pwr}} = \min(1, (\tau_{\text{abs}}/U_{\text{uncomp}}^{\text{prior}})^2) = 0.6640$ (`compute_certified_power_backoff`).

---

## 3. Complete Module-to-Theorem-to-Test Mapping

| Module Path | Size | Primary Functions / Classes | Linked Theory | Linked Verifier / Tests |
| :--- | :---: | :--- | :--- | :--- |
| `src/em_model.py` | 13.9 KB | `ReflectarrayConfig@L17`, `feed_taper_weights@L58`, `compute_tau_cont_margin@L232`, `inscribed_polygon_factor@L266` | L-Kgon, L-S2B | `verify_em.py:compute_tau_cont_margin_exact@L775` |
| `src/rotated_hull.py` | 7.0 KB | `HullLine@L18`, `build_cos_exact_hull_1d@L89` | L-S2A | `verify_em.py:_build_rational_rotated_hull_and_bound@L559`, `test_em_theory_benchmarks.py` |
| `src/tier0_pruning.py` | 9.3 KB | `solve_tier0_mainlobe_dp@L70` | Tier-0 DP | `test_em_theory_benchmarks.py` |
| `src/em_certifier.py` | 34.3 KB | `synthesize_discrete_phases_milp@L113`, `neumaier_shcherbina_bound@L434`, `certify_reflectarray@L612` | L-S2A, L-S2B, L-Kgon | `verify_em.py:verify_separated_certificate@L811`, `verify_collision_witness@L286` |
| `src/em_ddct.py` | 10.8 KB | `certify_deformation_region_ddct@L79`, `dense_grid_scan_baseline@L234` | Region B&B | `verify_em.py:verify_ddct_certificate@L915` |
| `src/em_codesign.py` | 22.3 KB | `solve_master_codesign_milp@L105`, `compute_master_global_lower_bound@L335`, `run_cegis_codesign@L372` | EM-CGR CEGIS | `benchmarks/run_tsp_polish.py` (`RunP2`), `benchmarks/run_stage9_final_paper.py` (`Run09b`) |
| `src/lossy_ellipsoid_hull.py` | 20.4 KB | `PlanarReflectarray2DConfig@L30`, `compute_2d_peano_cont_margin@L189`, `compute_ellipsoid_phase_half_widths@L210`, `build_lossy_annular_hull_1d@L285`, `build_passive_mutual_coupling_matrix@L489` | Theorem 1, L-S2B | `verify_em.py:_verify_inflection_split_lossy_line@L1556`, `verify_2d_lossy_collision@L1247` |
| `src/subarray_dual_decomp.py` | 18.3 KB | `partition_2d_subarrays@L74`, `_build_subarray_lossy_lp@L140`, `certify_2d_planar_decomposed@L227` | Theorem 2 (`EM-U7`) | `verify_em.py:verify_decomposed_dual_certificate@L1313` |
| `src/joint_sll_certifier.py` | 18.4 KB | `_combine_joint_phasors@L67`, `_build_joint_subarray_lp@L89`, `certify_joint_sll_2d@L167`, `find_tightest_joint_sll_db@L378` | Theorem 1 + Theorem 2 | `verify_em.py:verify_joint_sll_certificate@L1679`, `tests/test_tamper_resistance.py` |
| `src/online_probe_compensator.py` | 13.9 KB | `select_perimeter_probes_32x32@L50`, `compute_posterior_deformation_box@L90`, `compute_certified_power_backoff@L143`, `simulate_orbital_thermal_shock_200steps@L187` | Theorem 3A & 3B (`EM-U8`) | `verify_em.py:verify_online_probe_posterior@L1938` |
| `src/verify_em.py` | 93.8 KB | `cos_sin_interval@L182`, `verify_joint_sll_certificate@L1679`, `verify_online_probe_posterior@L1938`, `verify_certificates_file@L2000` | All Theorems (Soundness) | `tests/test_tamper_resistance.py` (6/6 tamper attacks), `tests/test_em_theory_benchmarks.py` |

---

## 4. Solver Tolerances, Complexity & Discrete-to-Continuous Handling

- **Continuous-to-Discrete Phase Quantization**: Nearest-phase projection onto $\mathcal{Q}(b_n)$ in `quantize_phases_nearest` / `quantize_2d_phases_nearest`, or exact binary one-hot selection in `solve_master_codesign_milp` (`scipy.optimize.milp`, HiGHS).
- **Floating-Point vs. Rational Guarantees**:
  - HiGHS LP/MILP solves use default IEEE-754 float64 tolerances (`~1e-7` primal/dual).
  - `src/verify_em.py` **never trusts** HiGHS primal objectives or float64 trigonometry: it converts dual multipliers to exact `Fraction`s, evaluates Neumaier–Shcherbina residual bounds with exact interval arithmetic (`_cos_sin_small_point` alternating Taylor series with `n_terms=6` and explicit remainder enclosure), and rejects any positive violation $> 0$.
- **Computational Complexity**:
  - Monolithic 2D LP scales superlinearly with $N$ (~52 s estimated/observed for monolithic $N=1024$); subarray dual decomposition (`EM-U7`) reduces per-iteration work to $G$ independent LPs of size $N_g = N/G$ (`61×` speedup, `0.852 s` for $N=1024$ with $4 \times 256$ subarrays and `6` dual iterations).
  - Online probe inference (`EM-U8`) is a single $3 \times 8$ matrix-vector product + $L_1$ row-norm multiply: $O(M K_p) = O(24)$ flops (`0.087 ms` normal, `0.013 ms` abstention in Python).
