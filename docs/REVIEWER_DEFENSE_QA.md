# IEEE TSP Reviewer Defense Q&A (`REVIEWER_DEFENSE_QA.md`)

Prepared responses to the four highest-probability IEEE TSP reviewer critiques, backed by frozen `v1.0-tsp-freeze` experimental evidence.

---

### Q1: Why did the 1,024-element certification initially appear to have a large (~9 dB) gap vs. physical MoM simulation, and how tight is the decomposition in reality?
**Defense**: The apparent `9.138 dB` gap (`-20.021 dB` vs `-29.159 dB`) was caused primarily by an **apples-to-oranges comparison** between an *adversarial worst-case* loss model ($\rho_n \in [0.85, 0.98]$ chosen coherently per element) and a *random i.i.d.* Monte Carlo draw of $\rho_n$ (whose spatial fluctuations average out by $1/\sqrt{N}$ to `-29.159 dB`, masking an `8.00 dB` adversarial blind spot!). When evaluated against the **true adversarial physical worst-case** (`-21.158 dB`), adaptive angular refinement ($\Delta u = 0.002 \implies \Delta\tau_{\text{cont}} = 0.001024$) reduces the certification gap to **`0.469 dB`** (`16 × 64`, `0.873 s`) and **`0.410 dB`** (`4 × 256`, `0.852 s`). On 8-element arrays against global non-convex `differential_evolution`, the gap is just **`0.151 dB`**.

---

### Q2: How do you handle near-field mutual coupling without full-wave EM re-simulation inside every branch-and-bound LP?
**Defense**: We adopt a **structured passive operator bound** $\mathbf{M} = \mathbf{I} + \mathbf{C}$ satisfying passive energy conservation $\|\mathbf{M}\|_2 \le 1$. Rather than ignoring mutual coupling or calling expensive full-wave solvers inside inner loops, we absorb the spectral norm $\|\mathbf{C}\|_2$ **bilaterally** into the joint mainlobe-sidelobe certificate via $\Delta_{\text{joint}} = (1 + \rho_{\text{eff}})\Delta\tau_{\text{couple}} + \Delta\tau_{\text{cont}}$, simultaneously bounding both sidelobe lift and mainlobe gain drop. Independent cross-validation against explicit complex impedance-like coupling matrices $\mathbf{M}_{64}$ and $\mathbf{M}_{1024}$ confirms **0% violation** (`-18.403 dB` vs `-14.242 dB` certified on 64-elem; `-29.159 dB` vs `-20.021 dB` certified on 1,024-elem).

---

### Q3: How do you prove that floating-point LP solver tolerances (HiGHS) or bugs in the certifier cannot produce a "False Safe" certificate?
**Defense**: We decouple **certificate search** (fast float64 HiGHS LP/MILP) from **certificate verification** (`src/verify_em.py`, written purely in Python's standard library using `fractions.Fraction` and fixed-point integer alternating Taylor series with provably sound outward rounding and **zero** floating-point tolerances). Furthermore, our negative tamper-resistance test suite (`tests/test_tamper_resistance.py`) injects **6 distinct malicious attacks** (breaking zero-sum $\sum \boldsymbol{\nu}_g = \mathbf{0}$, inverting outward rounding, deleting an angular grid cell, shrinking $\gamma_{\text{therm}}$, removing $\cos(\pi/K)$, and corrupting $\rho_{\text{lo}}$), achieving **6/6 (100%) strict rejection**.

---

### Q4: During online probe occlusion (`SAFE_ABSTENTION`), doesn't reverting to a static uncompensated codebook violate the SLL specification under large thermal shock?
**Defense**: Exactly—which is why `TSP-Polish` upgrades `SAFE_ABSTENTION` into a **Certified Degraded Operation Mode** (`src/online_probe_compensator.py`). Upon detecting $\Delta d_m^{\text{post}} > \Delta d_m^{\text{crit}}$ (`0.013 ms`), the controller engages a pre-certified transmit power backoff factor $\alpha_{\text{pwr}} = \min(1, (\tau_{\text{abs}} / U_{\text{uncomp}}^{\text{prior}})^2) = 0.6640$ (`-1.78 dB`), mathematically guaranteeing that absolute radiated sidelobe power stays strictly below the `-20.0 dB` regulatory radiation mask (`-39.06 dB` worst-case across steps 151–200) until probe telemetry recovers.
