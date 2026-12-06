# IEEE TSP Writing Handoff Guide (`AI_WRITING_HANDOFF.md`)

**Target Audience**: Co-authors and paper-writing AI assistants drafting the IEEE Transactions on Signal Processing (TSP) manuscript.
**Freeze Version**: `v1.0-tsp-freeze` (Unified `Patch-P0` + `TSP-Polish` Engine).

---

## 1. Unified Notation & Symbol Table (Single Source of Truth)

| Symbol | Mathematical Definition | Physical Meaning / Units |
| :--- | :--- | :--- |
| $N = N_x \times N_y$ | Total array elements ($8, 16, 32, 64, 1024$) | 1D linear or 2D planar RIS aperture |
| $b_n \in \{0, 1, 2, 4\}$ | Phase quantization bits of element $n$, $\sum_n b_n \le B$ | Discrete phase states $\mathcal{Q}(b_n) = \{2\pi m / 2^{b_n}\}$ |
| $w_n > 0$ | Horn-feed illumination amplitude taper ($\sum_n w_n = 1$) | $\propto \cos^q(\theta_{f,n}) / r_n$, $F/D = 0.75, q = 6$ |
| $\rho_n \in [\rho_{\text{lo}}, \rho_{\text{hi}}]$ | Element reflection amplitude ($[0.85, 0.98]$) | Real varactor / PIN-diode insertion loss fluctuation |
| $\mathbf{d} \in \mathcal{E}_{\text{ellip}}$ | Modal thermal deformation coefficients ($M \in \{2,3,4\}$) | $\sum_{m=1}^M (d_m / \Delta d_m)^2 \le \gamma_{\text{therm}}^2$, $\gamma_{\text{therm}} = 1.2$ |
| $h_n^{\text{ellip}}$ | $\min\big(\sum_m |\Phi_{m,n}|\Delta d_m, \gamma_{\text{therm}}\sqrt{\sum_m (\Phi_{m,n}\Delta d_m)^2}\big)$ | Element phase half-width under strain-energy ellipsoid (rad) |
| $\mathbf{u} = (u, v)$ | Direction-cosine observation coordinates | Mainbeam $\mathbf{u}_0$, continuous sidelobe domain $\mathcal{U}_{\text{SL}}$ |
| $\rho_{\text{eff}}$ | $\rho_{\text{SL}} \cos(\pi / K)$ | Polygon inscribed-circle contracted SLL ratio |
| $\Delta_{\text{joint}}$ | $(1 + \rho_{\text{eff}})\Delta\tau_{\text{couple}} + \Delta\tau_{\text{cont}}$ | Bilateral mutual-coupling + 2nd-order Peano solid-angle deduction |
| $\boldsymbol{\nu}_g \in \mathbb{R}^M$ | Subarray consensus dual multipliers ($\sum_{g=1}^G \boldsymbol{\nu}_g = \mathbf{0}$) | EM-U7 weak Lagrangian dual decomposition |
| $\mathbf{H}_{\text{probe}} \in \mathbb{R}^{K \times M}$ | Sparse perimeter calibration probe matrix ($K=8, M=3$) | Left-inverse $\mathbf{H}_{\text{probe}}^\dagger$, $\operatorname{cond}(\mathbf{H}_{\text{probe}}) = 1.028$ |
| $\alpha_{\text{pwr}} \in (0, 1)$ | Certified degraded-mode transmit power backoff factor | $\alpha_{\text{pwr}} = 0.6640$ (`-1.78 dB`) under probe occlusion |

---

## 2. Core Theoretical Pillars (Final TSP-Polish Statements)

1. **Theorem 1 (Inflection-Split Lossy Annular Hull & Correlation-Preserving Joint SLL Certification)**:
   For any shared $(\mathbf{d}, \boldsymbol{\rho}) \in \mathcal{E}_{\text{ellip}} \times [\rho_{\text{lo}}, \rho_{\text{hi}}]^N$, the joint mainlobe-sidelobe violation $\operatorname{Re}(e^{-j\alpha_k}AF_0(\mathbf{u}_{\text{SL}})) - \rho_{\text{eff}}\operatorname{Re}(e^{-j\phi_0}AF_0(\mathbf{u}_0))$ reduces identically via per-element phasor combination to $\sum_n (w_n A_n)\rho_n \cos(\gamma_n + \delta_n(\mathbf{d}))$. Splitting sign-crossing intervals $[\underline{\phi}, \overline{\phi}]$ at $\pm\pi/2$ eliminates mixed-region constant bias (`+64.6%` hull tightness gain) and shrinks 8-element certification tightness gap from `1.016 dB` to **`0.151 dB`**.
2. **Theorem 2 (`EM-U7` Subarray Weak Dual Decomposition)**:
   Partitioning a $32 \times 32 = 1,024$-element 2D RIS into $G$ disjoint physical subarrays with zero-sum consensus multipliers $\sum_{g=1}^G \boldsymbol{\nu}_g = \mathbf{0}$ yields a provably sound global upper bound $\sum_{g=1}^G U_g(\boldsymbol{\nu}_g) + \Delta_{\text{joint}} \le 0$. With adaptive angular refinement ($\Delta u = 0.002$) and `4 × 256` subarrays, 1,024-element certification closes in **`0.852 s`** at **`-20.748 dB`** (gap **`0.410 dB`** vs adversarial physical worst-case `-21.158 dB`).
3. **Theorem 3 (`EM-U8` Online Sparse Probe Contraction & Certified Degraded Mode)**:
   With $K = 8$ perimeter probes and bounded measurement error $\|\mathbf{e}\|_\infty \le \sigma_{\text{probe}}$, the deterministic posterior residual half-width $\Delta d_m^{\text{post}} = \sum_{j=1}^K |(\mathbf{H}_{\text{probe}}^\dagger)_{m,j}|\sigma_{\text{probe}}$ shrinks `0.150 rad` to **`0.02333 rad` (`-84.4%`)** at $\sigma = 0.02\text{ rad}$ (`0.087 ms` online latency). Under probe occlusion ($\sigma = 0.25\text{ rad}$), `SAFE_ABSTENTION` triggers in **`0.013 ms`** and switches to certified transmit power backoff $\alpha_{\text{pwr}} = 0.6640$ (`-1.78 dB`), strictly preserving the absolute sidelobe radiation mask.

---

## 3. Master Unified Benchmark Table (All Numbers Verified in `v1.0-tsp-freeze`)

| Experiment / Figure | Scale / Budget | Method | Certified SLL (dB) | Physical Worst SLL (dB) | Gap (dB) | Verdict | Time |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| `Tightness_8elem_Indep` | 8 / 16-bit | Independent ML/SL | `-13.266` | `-14.282` (DE) | `1.016` | `SEPARATED` | `0.208 s` |
| `Tightness_8elem_Joint` | 8 / 16-bit | **Joint SLL (Patch-P0)** | **`-14.131`** | `-14.282` (DE) | **`0.151`** | **`SEPARATED`** | `0.025 s` |
| `Baseline_NSGA2` | 16 / 32-bit | NSGA-II + 200 MC | N/A | `-12.983` (violates -14 dB) | — | `COLLISION` | `0.563 s` |
| `Baseline_SOCP` | 16 / 32-bit | Robust SOCP + Round | N/A | `-11.615` (violates -14 dB) | — | `COLLISION` | `0.019 s` |
| `Ours_EMCGR_16elem` | 16 / 32-bit | **EM-CGR (OptGap 9.03%)** | **`-14.678`** | **`-14.824`** | **`0.146`** | **`SEPARATED`** | `0.178 s` |
| `2D_64_Joint` | $8\times 8$ / 128-bit | Lossy+Ellip+Cont+MC | **`-14.242`** | `-18.403` (MoM) | `4.161` | **`SEPARATED`** | `0.032 s` |
| `2D_1024_16x64_Opt` | $32\times 32$ / 2048-bit | `16 × 64` + $\Delta u=0.002$ | **`-20.689`** | `-21.158` (Adversarial) | **`0.469`** | **`SEPARATED`** | `0.873 s` |
| `2D_1024_4x256_Opt` | $32\times 32$ / 2048-bit | **`4 × 256` + $\Delta u=0.002$** | **`-20.748`** | `-21.158` (Adversarial) | **`0.410`** | **`SEPARATED`** | `0.852 s` |
| `Online_Probe_Normal` | $32\times 32$ / 2048-bit | 8 probes ($\sigma=0.02$) | **`-20.748`** | `-32.130` | — | **`COMPENSATED`** | `0.087 ms` |
| `Online_Probe_Occluded` | $32\times 32$ / 2048-bit | Occluded ($\sigma=0.25$) | $\alpha_{\text{pwr}}=0.6640$ | `-39.060` (abs mask) | — | **`ABSTAINED`** | `0.013 ms` |

---

## 4. Strict Writing Red Lines (DO NOT VIOLATE)

1. **NEVER** report `UNRESOLVED` / `UNKNOWN` as physical infeasibility; always preserve strict tri-state semantics (`SAFE / UNSAFE / UNKNOWN` or `SEPARATED / COLLISION / UNRESOLVED`).
2. **NEVER** compare a random i.i.d. loss simulation (`-29.159 dB`) directly against an adversarial worst-case lossy certificate (`-20.748 dB`) without explicitly distinguishing random vs. adversarial loss models (`-21.158 dB` adversarial -> `0.410 dB` true tightness gap).
3. **NEVER** claim that `SAFE_ABSTENTION` maintains nominal SLL without power backoff; always state that `SAFE_ABSTENTION` transitions to the **certified degraded operation mode** with transmit power backoff $\alpha_{\text{pwr}} = 0.6640$ (`-1.78 dB`).
4. **NEVER** claim floating-point LP outputs are self-certifying; always emphasize the **two-layer proof-carrying architecture** (HiGHS front-end + zero-tolerance pure-stdlib `fractions.Fraction` back-end `verify_em.py`, verified with 6/6 tamper rejection).
