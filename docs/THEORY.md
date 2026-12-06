# Theoretical Foundations & Formal Audit (`docs/THEORY.md`)

**Project**: Project 63 — Reconfigurable Reflectarray (RIS) Deterministic Certification & Mixed-Precision Co-Design  
**Source Commit**: `f67b1a090c08ba6de34fc3bf8b47f58757d87f4f` (`v1.0-tsp-freeze`)  
**Audit Scope**: Audited using the `theorem-and-claim-audit` methodology (symbols, domains, quantifiers, assumptions, algebraic steps, physical boundaries, counterexamples, and first unproved/unformalized steps). **Note**: AI audit $\neq$ mechanized formal proof (Coq/Lean); this repository does not bundle a standalone `.tex` manuscript proof appendix (see Section 5).

---

## 1. Unified Symbol, Unit, and Domain Table

| Symbol | Domain / Shape | Units | Mathematical Definition & Physical Meaning |
| :--- | :--- | :---: | :--- |
| $N = N_x \times N_y$ | $\mathbb{Z}_{>0}$ ($8, 16, 32, 64, 1024$) | count | Number of reflectarray / RIS unit cells (1D linear or 2D planar aperture) |
| $\mathbf{r}_n = (x_n, y_n)$ | $\mathbb{R}^2$ | $\lambda$ | Element center coordinates in wavelengths (half-wavelength spacing $d_x = d_y = 0.5\lambda$) |
| $b_n$ | $\{0, 1, 2, 4\}$ | bits | Discrete phase quantization resolution of element $n$, subject to $\sum_{n=1}^N b_n \le B$ |
| $\mathcal{Q}(b_n)$ | finite subset of $[0, 2\pi)$ | rad | Discrete phase alphabet $\{2\pi m / 2^{b_n} : m \in \{0,\dots,2^{b_n}-1\}\}$ (for $b_n=0$, $\mathcal{Q}(0)=\{0\}$) |
| $w_n$ | $(0, 1)$, $\sum_{n=1}^N w_n = 1$ | dimensionless | Horn-feed illumination amplitude taper $\propto \cos^q(\theta_{f,n}) / r_n$ ($F/D = 0.75, q = 6$) |
| $\rho_n$ | $[\rho_{\text{lo}}, \rho_{\text{hi}}] \subseteq (0, 1]$ | dimensionless | Element reflection amplitude under real varactor/PIN-diode loss (benchmark: $[0.85, 0.98]$) |
| $\mathbf{d} = (d_1,\dots,d_M)^\top$ | $\mathcal{E}_{\text{ellip}} \subset \mathbb{R}^M$ | rad | Modal thermoelastic/structural surface deformation coefficients ($M \in \{2,3,4\}$) |
| $\Phi_{m,n}$ | $\mathbb{R}^{M \times N}$ | dimensionless | Spatial basis value of deformation mode $m$ at element $n$ (1D cosine/sine ripples or 2D saddle/bowl/twist/edge-curl modes) |
| $\delta_n(\mathbf{d})$ | $\sum_{m=1}^M \Phi_{m,n} d_m$ | rad | Induced phase perturbation at element $n$ |
| $\mathcal{E}_{\text{ellip}}$ | $\subset \mathbb{R}^M$ | rad | Coupled box-ellipsoid uncertainty set: $|d_m| \le \Delta d_m\;\forall m$ and $\sum_{m=1}^M (d_m/\Delta d_m)^2 \le \gamma_{\text{therm}}^2$ ($\gamma_{\text{therm}} = 1.2$) |
| $h_n^{\text{ellip}}$ | $\mathbb{R}_{\ge 0}$ | rad | Tight element phase half-width: $\min\!\big(\sum_m |\Phi_{m,n}|\Delta d_m,\;\gamma_{\text{therm}}\sqrt{\sum_m (\Phi_{m,n}\Delta d_m)^2}\big)$ |
| $\mathbf{u} = (u, v)$ | $u^2 + v^2 \le 1$ | dimensionless | Direction-cosine observation coordinates; mainbeam $\mathbf{u}_0$, continuous sidelobe domain $\mathcal{U}_{\text{SL}}$ |
| $\phi_n^{\text{nom}}(\mathbf{u})$ | $\mathbb{R}$ | rad | Nominal element phase $\psi_n^{\text{feed}} + \theta_n^{\text{quant}} + 2\pi(x_n u + y_n v)$ |
| $AF_0(\mathbf{u}; \mathbf{d}, \boldsymbol{\rho})$ | $\mathbb{C}$ | dimensionless | Uncoupled lossy array factor $\sum_{n=1}^N w_n \rho_n \exp\!\big(j(\phi_n^{\text{nom}}(\mathbf{u}) + \delta_n(\mathbf{d}))\big)$ |
| $\mathbf{M} = \mathbf{I}_N + \mathbf{C}$ | $\mathbb{C}^{N \times N}$, $\|\mathbf{M}\|_2 \le 1$ | dimensionless | Structured passive mutual coupling operator with spectral-norm perturbation bound $\|\mathbf{C}\|_2 \le \epsilon_C$ |
| $K$ | $\mathbb{Z}_{\ge 3}$ (default $16$ or $32$) | count | Number of regular polygon faces outer-approximating complex disk $|z| \le \tau$ |
| $\rho_{\text{eff}}$ | $\rho_{\text{SL}} \cos(\pi/K)$ | dimensionless | Inscribed-circle contracted sidelobe ratio (closes polygon over-approximation gap on mainlobe/sidelobe) |
| $\Delta\tau_{\text{cont}}$ | $\mathbb{R}_{\ge 0}$ | dimensionless | 2nd-order Peano continuous solid-angle interpolation remainder bound |
| $\Delta\tau_{\text{couple}}$ | $\mathbb{R}_{\ge 0}$ | dimensionless | Mutual-coupling spectral-norm array-factor perturbation bound $\le \|\mathbf{w}\|_2 \|\mathbf{C}\|_2 \rho_{\text{hi}} \sqrt{N}$ (or exact weighted bound) |
| $\Delta_{\text{joint}}$ | $(1 + \rho_{\text{eff}})\Delta\tau_{\text{couple}} + \Delta\tau_{\text{cont}}$ | dimensionless | Total bilateral coupling + continuous-angle margin deducted from joint SLL certificate |
| $\boldsymbol{\nu}_g$ | $\mathbb{R}^M$, $\sum_{g=1}^G \boldsymbol{\nu}_g = \mathbf{0}$ | rad$^{-1}$ | Zero-sum subarray consensus Lagrangian multipliers for $G$ disjoint subarrays |
| $\mathbf{H}_{\text{probe}}$ | $\mathbb{R}^{K_p \times M}$ | dimensionless | Sparse perimeter calibration probe observation matrix ($K_p = 8, M = 3$, $\operatorname{cond}(\mathbf{H}_{\text{probe}}) = 1.028$) |
| $\alpha_{\text{pwr}}$ | $(0, 1]$ | linear power | Certified degraded-mode transmit power backoff factor ($\alpha_{\text{pwr}} = 0.6640$, i.e., $-1.78\text{ dB}$) |

---

## 2. Standing Assumptions & Problem Statement

- **A1 (Deterministic Worst-Case Set Membership)**: Structural deformation $\mathbf{d}$ and reflection losses $\boldsymbol{\rho}$ are unknown-but-bounded in $\mathcal{U} = \mathcal{E}_{\text{ellip}} \times [\rho_{\text{lo}}, \rho_{\text{hi}}]^N$. No probability distribution is assumed for certification (unlike Monte Carlo baselines).
- **A2 (Passive Linear Mutual Coupling Operator)**: Mutual coupling is modeled as a linear passive operator $\mathbf{M} = \mathbf{I}_N + \mathbf{C}$ satisfying energy conservation $\|\mathbf{M}\|_2 \le 1$ and known spectral bound $\|\mathbf{C}\|_2 \le \epsilon_C$. **Boundary**: This is a structured operator bound, *not* a full-wave Maxwell/MoM/HFSS solver inside the certification loop.
- **A3 (Fixed Nominal Feed & Far-Field Array Factor)**: Element patterns are absorbed into the illumination weights $w_n > 0$ ($\sum_n w_n = 1$) and far-field planar wave propagation $2\pi(x_n u + y_n v)$.
- **A4 (Bounded Probe Noise in Online Mode)**: For `EM-U8`, calibration probes observe $\mathbf{y} = \mathbf{H}_{\text{probe}}\mathbf{d} + \mathbf{e}$ with deterministic element-wise noise bound $\|\mathbf{e}\|_\infty \le \sigma_{\text{probe}}$ (normal regime $\sigma = 0.02\text{ rad}$; occluded fault regime $\sigma = 0.25\text{ rad}$).

**Certification Target (Deterministic Joint SLL)**: Given a discrete phase allocation $\mathbf{b}, \boldsymbol{\theta}$, target relative sidelobe ratio $\rho_{\text{SL}} = 10^{\text{SLL}_{\text{dB}}/20}$, and continuous sidelobe region $\mathcal{U}_{\text{SL}}$, prove that for **all** $\mathbf{u} \in \mathcal{U}_{\text{SL}}$ and **all** $(\mathbf{d}, \boldsymbol{\rho}) \in \mathcal{U}$:
$$
|AF(\mathbf{u}; \mathbf{d}, \boldsymbol{\rho})| \le \rho_{\text{SL}} \, |AF(\mathbf{u}_0; \mathbf{d}, \boldsymbol{\rho})|.
$$

---

## 3. Core Lemmas & Theorems (Unified Numbering & Original EM-T Mapping)

### Lemma L-Kgon (Inscribed-Circle Polygon Contraction; Patch-P0)
For any $z \in \mathbb{C}$ and regular $K$-gon directions $\alpha_k = 2\pi k / K$ ($k = 0,\dots,K-1$),
$$
\max_{k \in \{0,\dots,K-1\}} \operatorname{Re}(e^{-j\alpha_k} z) \ge \cos\!\left(\frac{\pi}{K}\right) |z|.
$$
Therefore, if $\operatorname{Re}(e^{-j\alpha_k} AF_0(\mathbf{u})) - \rho_{\text{eff}} \operatorname{Re}(e^{-j\phi_0} AF_0(\mathbf{u}_0)) + \Delta_{\text{joint}} \le 0$ holds for all $k = 0,\dots,K-1$ with $\rho_{\text{eff}} = \rho_{\text{SL}} \cos(\pi/K)$ and unit-modulus reference phase $e^{-j\phi_0}$, then:
$$
|AF_0(\mathbf{u})| \le \frac{\max_k \operatorname{Re}(e^{-j\alpha_k} AF_0(\mathbf{u}))}{\cos(\pi/K)} \le \rho_{\text{SL}} \operatorname{Re}(e^{-j\phi_0} AF_0(\mathbf{u}_0)) - \frac{\Delta_{\text{joint}}}{\cos(\pi/K)} \le \rho_{\text{SL}} |AF_0(\mathbf{u}_0)| - \frac{\Delta_{\text{joint}}}{\cos(\pi/K)}.
$$
- **Status**: `ALGEBRAICALLY_COMPLETE` & exact-rational checked in `src/verify_em.py` (`_polygon_rational_constants`, `verify_joint_sll_certificate`).

### Lemma L-S2A (Rotated 1D Exact Cosine Convex Hull; EM-T S2A)
For any phase interval $\phi \in [\underline{\phi}, \overline{\phi}]$ with width $w = \overline{\phi} - \underline{\phi} < 2\pi$, the upper concave envelope of $\cos(\phi)$ is given by at most a single affine line (secant or tangent found by 1D bisection of $g_u(\phi^*)$) after reducing into $[-\pi, \pi]$.
- **Implementation**: `src/rotated_hull.py` (`build_cos_exact_hull_1d`).
- **Status**: `ALGEBRAICALLY_COMPLETE` & verified in `src/verify_em.py` (`_build_rational_rotated_hull_and_bound`).

### Lemma L-S2B (2nd-Order Peano Continuous Solid-Angle Deduction; EM-T S2B)
For a 2D uniform direction-cosine grid with cell half-widths $(\Delta u/2, \Delta v/2)$ and element coordinates $(x_n, y_n)$ (in wavelengths), any point $\mathbf{u}$ inside a cell with corners $\mathbf{u}^{(c)}$ satisfies:
$$
|AF_0(\mathbf{u})| \le \max_{c} |AF_0(\mathbf{u}^{(c)})| + \Delta\tau_{\text{cont}}, \qquad \Delta\tau_{\text{cont}} = \frac{\pi^2}{2}\rho_{\text{hi}} \sum_{n=1}^N w_n \big(|x_n|\Delta u + |y_n|\Delta v\big)^2.
$$
(For 1D arrays, $y_n = 0$ and $\Delta\tau_{\text{cont}} = \frac{\pi^2}{2} \rho_{\text{hi}} (\Delta u)^2 \sum_n w_n x_n^2$.)
- **Implementation**: `src/em_model.py` (`compute_tau_cont_margin`), `src/lossy_ellipsoid_hull.py` (`compute_2d_peano_cont_margin`), `src/verify_em.py` (`compute_tau_cont_margin_exact`).
- **Status**: `ALGEBRAICALLY_COMPLETE` (standard multivariate Taylor/Peano remainder bound on $e^{j 2\pi (x_n u + y_n v)}$ with $|f''| \le (2\pi(|x_n|\Delta u + |y_n|\Delta v))^2$ over half-step $\frac{1}{2}$, yielding factor $\frac{1}{8}(2\pi)^2 = \frac{\pi^2}{2}$).

### Theorem 1 (Inflection-Split Lossy Annular Hull & Correlation-Preserving Joint SLL Certification; EM-T S4A + Patch-P0)
For any fixed sidelobe angle $\mathbf{u} \in \mathcal{U}_{\text{SL}}$, polygon direction $\alpha_k$, mainlobe angle $\mathbf{u}_0$, and reference phase $\phi_0$, the correlation-preserving joint violation functional is:
$$
J_k(\mathbf{d}, \boldsymbol{\rho}) \triangleq \operatorname{Re}\!\big(e^{-j\alpha_k} AF_0(\mathbf{u}; \mathbf{d}, \boldsymbol{\rho})\big) - \rho_{\text{eff}}\operatorname{Re}\!\big(e^{-j\phi_0} AF_0(\mathbf{u}_0; \mathbf{d}, \boldsymbol{\rho})\big).
$$
1. **Exact Per-Element Phasor Reduction**: Because $\delta_n(\mathbf{d})$ and $\rho_n$ are shared between mainlobe and sidelobe,
   $$
   J_k(\mathbf{d}, \boldsymbol{\rho}) = \sum_{n=1}^N w_n A_n \rho_n \cos\!\big(\gamma_n + \delta_n(\mathbf{d})\big),
   $$
   where $A_n e^{j\gamma_n} = e^{j(\phi_n^{\text{nom}}(\mathbf{u}) - \alpha_k)} - \rho_{\text{eff}} e^{j(\phi_n^{\text{nom}}(\mathbf{u}_0) - \phi_0)}$ with $A_n \ge 0$.
2. **Inflection-Split Lossy Annular Upper Envelope**: For $\phi \in [\underline{\phi}, \overline{\phi}]$ and $\rho \in [\rho_{\text{lo}}, \rho_{\text{hi}}]$, the worst-case lossy function is $f_{\text{lossy}}(\phi) = \max_{\rho \in [\rho_{\text{lo}}, \rho_{\text{hi}}]} \rho \cos(\phi) = \rho_{\text{hi}} \cos(\phi)$ when $\cos(\phi) \ge 0$, and $\rho_{\text{lo}} \cos(\phi)$ when $\cos(\phi) < 0$. Splitting sign-crossing intervals at the inflection points $\phi \equiv \pm \pi/2 \pmod{2\pi}$ and taking the upper concave envelope across the sub-intervals yields a strictly tighter affine upper bound $a_n \phi + b_n \ge f_{\text{lossy}}(\phi)$ than a single constant-bias shift (`+64.6%` hull tightness gain).
3. **Bilateral Mutual Coupling & Continuous-Angle Margin**: Under passive coupling $\mathbf{M} = \mathbf{I} + \mathbf{C}$ with $|AF(\mathbf{u}) - AF_0(\mathbf{u})| \le \Delta\tau_{\text{couple}}$ everywhere, certifying $\max_{\mathbf{d}\in\mathcal{E}_{\text{ellip}}, \boldsymbol{\rho}} J_k(\mathbf{d}, \boldsymbol{\rho}) + (1 + \rho_{\text{eff}})\Delta\tau_{\text{couple}} + \Delta\tau_{\text{cont}} \le 0$ for all $k$ guarantees $|AF(\mathbf{u})| \le \rho_{\text{SL}} |AF(\mathbf{u}_0)|$ over the entire continuous solid-angle cell.
- **Implementation**: `src/lossy_ellipsoid_hull.py` (`build_lossy_annular_hull_1d`), `src/joint_sll_certifier.py` (`_combine_joint_phasors`, `certify_joint_sll_2d`).
- **Verification**: `src/verify_em.py` (`_verify_inflection_split_lossy_line`, `verify_joint_sll_certificate`).
- **Audit Status**: `ALGEBRAICALLY_DERIVED_AND_RATIONAL_VERIFIED` (every step checked by exact rational arithmetic on certificate instances; no Coq/Lean formal proof).

### Theorem 2 (`EM-U7` Subarray Weak Lagrangian Dual Decomposition; EM-T S4B)
Partition the $N$-element array into $G$ disjoint physical subarrays $\mathcal{S}_1, \dots, \mathcal{S}_G$ ($\bigsqcup_{g=1}^G \mathcal{S}_g = \{1,\dots,N\}$). Introduce local deformation copies $\mathbf{d}_g \in \mathcal{E}_{\text{ellip}}$ and consensus multipliers $\boldsymbol{\nu}_g \in \mathbb{R}^M$ satisfying the exact zero-sum condition $\sum_{g=1}^G \boldsymbol{\nu}_g = \mathbf{0}$. Then for **any** valid zero-sum $\{\boldsymbol{\nu}_g\}_{g=1}^G$:
$$
\max_{\mathbf{d} \in \mathcal{E}_{\text{ellip}},\, \boldsymbol{\rho}} \sum_{g=1}^G J_{k,g}(\mathbf{d}, \boldsymbol{\rho}_g)
\le \sum_{g=1}^G \max_{\mathbf{d}_g \in \mathcal{E}_{\text{ellip}},\, \boldsymbol{\rho}_g} \Big( J_{k,g}(\mathbf{d}_g, \boldsymbol{\rho}_g) + \boldsymbol{\nu}_g^\top \mathbf{d}_g \Big)
\triangleq \sum_{g=1}^G U_{k,g}(\boldsymbol{\nu}_g).
$$
Furthermore, because each subarray LP is bounded via Neumaier–Shcherbina LP duality with exact rational outward rounding, **suboptimality of the dual multipliers $\boldsymbol{\nu}_g$ never compromises soundness** — it only affects tightness.
- **Implementation**: `src/subarray_dual_decomp.py` (`certify_2d_planar_decomposed`), `src/joint_sll_certifier.py` (`_build_joint_subarray_lp`, `certify_joint_sll_2d`).
- **Verification**: `src/verify_em.py` (`verify_decomposed_dual_certificate`, `verify_joint_sll_certificate`) enforces exact rational zero-sum $\sum_{g=1}^G \boldsymbol{\nu}_g = \mathbf{0}$ (Tamper Test 1 confirms instant `REJECT` if violated).
- **Audit Status**: `ALGEBRAICALLY_COMPLETE` (elementary weak duality: for any shared $\mathbf{d}$, $\sum_g \boldsymbol{\nu}_g^\top \mathbf{d} = (\sum_g \boldsymbol{\nu}_g)^\top \mathbf{d} = 0$).

### Theorem 3A (`EM-U8` Deterministic Online Sparse Probe Contraction; EM-T S5A)
Given $K_p$ perimeter calibration probes with full-column-rank observation matrix $\mathbf{H}_{\text{probe}} \in \mathbb{R}^{K_p \times M}$ ($K_p \ge M$) and left-inverse $\mathbf{H}_{\text{probe}}^\dagger = (\mathbf{H}_{\text{probe}}^\top \mathbf{H}_{\text{probe}})^{-1} \mathbf{H}_{\text{probe}}^\top$, under measurement error $\|\mathbf{e}\|_\infty \le \sigma_{\text{probe}}$, the least-squares estimate $\hat{\mathbf{d}} = \mathbf{H}_{\text{probe}}^\dagger \mathbf{y}$ satisfies the deterministic component-wise posterior error bound:
$$
|d_m - \hat{d}_m| \le \Delta d_m^{\text{post}} \triangleq \sum_{j=1}^{K_p} \big| (\mathbf{H}_{\text{probe}}^\dagger)_{m,j} \big| \, \sigma_{\text{probe}}, \qquad \forall m \in \{1,\dots,M\}.
$$
When $\Delta d_m^{\text{post}} \le \Delta d_m^{\text{crit}}$ for all $m$, applying online phase compensation $-\sum_m \Phi_{m,n} \hat{d}_m$ (nearest discrete state) maps the residual deformation into the offline-certified box $[-\Delta\mathbf{d}^{\text{crit}}, \Delta\mathbf{d}^{\text{crit}}]$, enabling sub-millisecond (`0.087 ms`) inheritance of the offline `Patch-P0` certificate.
- **Implementation**: `src/online_probe_compensator.py` (`compute_posterior_deformation_box`, `compute_compensated_phases`).
- **Verification**: `src/verify_em.py` (`verify_online_probe_posterior`, max rational discrepancy `7.63e-17` on Stage 9 bundle).
- **Audit Status**: `ALGEBRAICALLY_COMPLETE` (direct triangle inequality on $\mathbf{H}_{\text{probe}}^\dagger \mathbf{e}$).

### Theorem 3B (Certified Degraded Operation Mode under `SAFE_ABSTENTION`; TSP-Polish)
If $\exists m$ such that $\Delta d_m^{\text{post}} > \Delta d_m^{\text{crit}}$ (e.g., probe occlusion $\sigma_{\text{probe}} = 0.25\text{ rad}$), online compensation is aborted (`SAFE_ABSTENTION` in `0.013 ms`). Let $U_{\text{uncomp}}^{\text{prior}}$ be the pre-certified worst-case uncompensated sidelobe amplitude upper bound over the full prior deformation box $\mathcal{E}_{\text{prior}}$, and let $\tau_{\text{abs}}$ be the regulatory absolute sidelobe radiation mask. Scaling transmit power by
$$
\alpha_{\text{pwr}} = \min\!\left(1,\; \left(\frac{\tau_{\text{abs}}}{U_{\text{uncomp}}^{\text{prior}}}\right)^2\right)
$$
guarantees $\sqrt{\alpha_{\text{pwr}}} \, |AF_{\text{uncomp}}(\mathbf{u})| \le \tau_{\text{abs}}$ for all $\mathbf{u} \in \mathcal{U}_{\text{SL}}$ and all $\mathbf{d} \in \mathcal{E}_{\text{prior}}$.
- **Implementation**: `src/online_probe_compensator.py` (`compute_certified_power_backoff`, yielding $\alpha_{\text{pwr}} = 0.6640$, i.e., $-1.78\text{ dB}$).
- **Audit Status**: `ALGEBRAICALLY_COMPLETE` (monotonicity of linear transmit power scaling; **important physical boundary**: preserves the *absolute* radiated sidelobe mask at the cost of $-1.78\text{ dB}$ mainlobe EIRP, not nominal relative SLL without backoff).

---

## 4. Explicit Exclusions, Counterexamples & Physical Boundaries

1. **DOA No-Go Theorem Excluded**: Earlier exploratory theory discussed a DOA resolution No-Go bound; it is **explicitly excluded** from the main theorem set of `v1.0-tsp-freeze`. Only an aperture CRLB proxy curve appears in `outputs_final_paper/paper_plot_data/fig1_doa_gain_pareto.csv`.
2. **Exact Rational Perfect-Null Counterexample (EM-T Stage 1)**: `tests/test_em_theory_benchmarks.py` (`solve_emt_perfect_null_counterexample`) and `src/verify_em.py` (`verify_theory_perfect_null`) verify a constructive counterexample proving that discrete-phase feasibility cannot be judged by unconstrained continuous approximations alone.
3. **Adversarial vs. Random Loss Counterexample (TSP-Polish)**: On $N = 1024$ elements, random i.i.d. $\rho_n \in [0.85, 0.98]$ yields `-29.159 dB` SLL because independent fluctuations average out as $O(1/\sqrt{N})$, whereas coherent worst-case $\rho_n$ produces `-21.158 dB` (`8.00 dB` blind spot). Comparing a worst-case certificate (`-20.748 dB`) against random loss simulation is invalid.
4. **Full-Wave EM & Hardware Boundary**: Mutual coupling is bounded by a passive operator norm $\|\mathbf{C}\|_2$ rather than full-wave Maxwell/HFSS/CST simulation or anechoic chamber measurements. Nonlinear mutual coupling (e.g., varactor bias-dependent inter-cell impedance change beyond $\|\mathbf{C}\|_2$) is outside the certified scope.

---

## 5. Theorem-and-Claim-Audit Summary (First Unproved / Unformalized Steps)

| Item | Proof Status | First Unproved / Unformalized Step & Impact |
| :--- | :--- | :--- |
| Lemma L-Kgon, Theorem 2 (`EM-U7`), Theorem 3A (`EM-U8`), Theorem 3B | `ALGEBRAICALLY_COMPLETE` (elementary inequalities) | No mechanized proof (Coq/Lean) and no standalone `.tex` manuscript proof appendix bundled in repo; algebraic derivations are concise and directly enforced in `src/verify_em.py`. |
| Lemma L-S2B (2D Peano Remainder) | `DERIVED_BOUND` | Relies on $C^2$ remainder bound of $e^{j 2\pi(x_n u + y_n v)}$ over rectangular $(u,v)$ cells; assumes constant element illumination $w_n$ across the cell (no angle-dependent element pattern variation inside a cell). |
| Theorem 1 (Inflection-Split Hull + Joint SLL) | `DERIVED_AND_INSTANCE_VERIFIED` | Bisection tangency optimality in `build_lossy_annular_hull_1d` is numerically solved in float64; **soundness** does not depend on float64 optimality because `verify_em.py` (`_verify_inflection_split_lossy_line`) re-verifies every affine upper bound at endpoints and inflection points in exact `fractions.Fraction` arithmetic. However, global worst-case *tightness* (how small the gap is for arbitrary $N$) is empirically characterized, not proven analytically. |
| EM-CGR Global Optimality (`src/em_codesign.py`) | `EMPIRICAL_BOUND_PER_INSTANCE` | Global optimality gap (`9.03%` on 16-elem/32-bit) is certified per instance via Master MILP lower bound $L_{\text{design}}$ vs. feasible certified upper bound $U_{\text{design}}$; finite-step convergence to 0% gap is not guaranteed in general without branching on continuous phase tolerances. |
