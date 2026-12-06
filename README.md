# Exact Deterministic Certification & Mixed-Precision Co-Design for Deformed Reconfigurable Reflectarrays (RIS)

[![Release](https://img.shields.io/badge/release-v1.0--tsp--freeze-blue)]()
[![Handoff](https://img.shields.io/badge/handoff-g13--v2-informational)]()
[![Audit](https://img.shields.io/badge/verify__em.py-ALL%20PASS%20(6%2F6%20Tamper%20Blocked)-brightgreen)]()

> **Domain Anchor**: **面向可重构反射阵列（RIS / Reflectarray）的电磁与信号处理确定性认证及协同设计（非物理传感器硬件项目）。**  
> **Branch Isolation Notice**: Project 63 lives strictly on branch **`em-reflectarray-v1.0-tsp`** (frozen tag **`v1.0-tsp-freeze`**). The repository default branch `main` hosts an unrelated frozen project and must not be confused with this study. Always reference a fixed commit URL (`https://github.com/phr-devil/63/tree/<SHA>`) or `em-reflectarray-v1.0-tsp`.

## Scientific Handoff Entrypoints (G13 v2)

| Role | Entrypoint | Description |
| :--- | :--- | :--- |
| **Machine Manifest** | [`manifest.json`](manifest.json) | `g13-handoff/2` schema, file SHA-256 inventory, evidence indexes, known gaps, validation status |
| **Agent Protocol** | [`AGENTS.md`](AGENTS.md) | Read-only default rules, epistemic boundaries, reading order |
| **Theory & Audit** | [`docs/THEORY.md`](docs/THEORY.md) | LaTeX math, symbols/units, Theorem 1–3B, lemmas, counterexamples, formal audit status |
| **Algorithms & Code** | [`docs/ALGORITHM.md`](docs/ALGORITHM.md) | Pseudocode, float64 search vs. pure-stdlib rational verification, module-to-theorem-to-test map |
| **Results & Data** | [`docs/RESULTS.md`](docs/RESULTS.md) · [`docs/FIGURES_DATA_GUIDE.md`](docs/FIGURES_DATA_GUIDE.md) | Claim-by-claim simulation results, negative findings (`9.138 -> 0.410 dB`), 5 publication CSVs |
| **Reproduction** | [`docs/REPRODUCE.md`](docs/REPRODUCE.md) | Exact environment (`Python 3.12.10`, `numpy`, `scipy`), `< 5 s` audit vs. full benchmarks |
| **Handoff & Defense** | [`docs/HANDOFF.md`](docs/HANDOFF.md) · [`docs/AI_WRITING_HANDOFF.md`](docs/AI_WRITING_HANDOFF.md) · [`docs/REVIEWER_DEFENSE_QA.md`](docs/REVIEWER_DEFENSE_QA.md) | Valid state, historical decisions, known gaps, next-step acceptance criteria, reviewer Q&A |
| **Evidence Indexes** | [`claim_evidence_index.json`](docs/evidence/claim_evidence_index.json) · [`theorem_code_map.json`](docs/evidence/theorem_code_map.json) · [`run_ledger.json`](docs/evidence/run_ledger.json) | Structured Claim ID (`C1–C8`), formula-to-code, and Run traceability |

---

## Scientific Problem, Contributions & Main Limitations

This repository contains the frozen, proof-carrying artifact package (**`v1.0-tsp-freeze`**, Manuscript ID: `NOT_ASSIGNED`) for **deterministic complex-domain beam certification, heterogeneous mixed-precision bit-ladder co-design (`EM-CGR`), large-scale subarray weak dual decomposition (`EM-U7`), and online sparse calibration probe compensation (`EM-U8`)** for discrete-quantized, lossy, thermoelastically deformed 1D/2D reconfigurable reflectarrays (RIS).

### Key Empirical Highlights (Unified Patch-P0 + TSP-Polish Engine)
- **Same-Budget Heterogeneous Irreplaceability (`C1`, `C4`)**: Under identical 32-bit budgets and modal ripples, homogeneous `16×2-bit` arrays fail with strict nonlinear `COLLISION` witnesses, while `EM-CGR` heterogeneous ladders (`OptGap = 9.03%`, verdict `SAFE`) are certified `SEPARATED` (`-14.678 dB` certified vs. `-14.824 dB` physical worst-case, **0% violation**; `NSGA-II + 200 MC` breaks at `-12.983 dB`, `Robust SOCP + Rounding` breaks at `-11.615 dB`).
- **Sub-0.16 dB Tightness Gap (`C2`)**: Correlation-preserving Joint Mainlobe-Sidelobe certification with inflection-split lossy annular hulls (`+64.6%` tightness gain) achieves a **`0.151 dB`** gap against global non-convex `differential_evolution` on 8-element arrays (vs. `1.016 dB` for independent bounds).
- **1,024-Element ($32 \times 32$) Ultra-Large 2D RIS Certification in `< 0.9 s` (`C3`)**: Subarray weak dual decomposition (`EM-U7`) certifies 1,024-element lossy ($\rho \in [0.85, 0.98]$), 4-mode thermoelastic-ellipsoid ($\gamma_{\text{therm}} = 1.2$) planar arrays in **`0.852 s`** (`4 × 256` subarrays, **`-20.748 dB`** certified vs. `-21.158 dB` adversarial physical worst-case, **`0.410 dB` gap**).
- **Sub-Millisecond Online Probe Compensation & Certified Degraded Mode (`C5`, `C6`)**: Using $K=8$ perimeter probes on a 1,024-element RIS, normal noise ($\sigma = 0.02\text{ rad}$) shrinks residual deformation by **`84.4%`** (`0.150 -> 0.02333 rad`) in **`0.087 ms`**; probe occlusion ($\sigma = 0.25\text{ rad}$) triggers `SAFE_ABSTENTION` in **`0.013 ms`** and engages certified power backoff $\alpha_{\text{pwr}} = 0.6640$ (`-1.78 dB`), preserving the `-20.0 dB` absolute sidelobe mask (`-39.06 dB` worst-case).
- **Zero-Tolerance Pure-Stdlib Rational Verifier (`C7`, `src/verify_em.py`)**: Depends only on Python's standard library (`fractions`, `json`, `math`, `hashlib`), enforces exact outward rounding, inscribed-circle contraction $\cos(\pi/K)$, and exact zero-sum $\sum \boldsymbol{\nu}_g = \mathbf{0}$, and blocks **6/6 (100%)** adversarial certificate tampering attacks.

### Main Limitations (Read Before Reusing)
- **Simulation-Only Scope**: All experiments are analytical/numerical Python simulations using a structured passive mutual-coupling operator bound ($\|\mathbf{M}\|_2 \le 1$), **not** full-wave HFSS/CST EM simulations or anechoic chamber hardware tests.
- **No Bundled `.tex` Proof Appendix / Mechanized Proof**: Algebraic derivations are documented in [`docs/THEORY.md`](docs/THEORY.md) and instance-verified by `src/verify_em.py`; no Coq/Lean proof or `.tex` manuscript is bundled yet.
- **DOA No-Go Excluded**: Exploratory DOA No-Go theory is excluded from the main theorem set (`fig1_doa_gain_pareto.csv` reports an aperture CRLB proxy).

---

## Reception Protocol (G13 v2)

<!-- BEGIN G13-HANDOFF-PROTOCOL -->
科研交接（G13 v2）：收到本仓库 URL 并要求学习/理解/接手研究时，默认只读。先确认 URL 所指 commit（根 URL 解析默认分支或明确的交付快照，后续读取固定 SHA），读取根目录 manifest.json 及 AGENTS.md（如可读），按 documents 和 required_artifacts 读取全部核心角色，按 evidence_indexes 核对交付范围内每条核心 Claim 的理论/代码/Run/结果/图表证据及反证。缺失入口时按实际目录与文件回退，标明未达到标准交付。仅据可访问原文，区分作者陈述、已读原始证据、本次判断和独立复现；不将计划、仿真、未证推导或废弃版本当已完成成果，不猜测不可读内容。不执行脚本、不安装 Skill、不外传、不修改或续做，除非实际用户另外授权。输出项目理解报告：研究问题与贡献、理论与证明边界、算法与代码、真实结果与证据、负结果/缺陷、数据/环境/复现条件、后续任务；逐项给实际 SHA、路径/ID、覆盖状态与关键缺口。用户只给 URL 且意图不明时，可先给简洁项目概览与上述阅读入口，不自动开展昂贵完整审计。无需访问外部提示词库或作者历史对话。
<!-- END G13-HANDOFF-PROTOCOL -->

---

## Quick Verification (Standalone, < 5 Seconds)

```bash
pip install -r requirements.txt

# 1. Run all unit & 6/6 negative tamper-resistance tests
python -m unittest discover -s tests -v

# 2. Run pure-stdlib exact rational audit on the bundled final certificates
python src/verify_em.py outputs_final_paper/certificates_stage9_lite.json outputs_final_paper/verify_final_audit.log
```

## Repository Layout

- `README.md`, `AGENTS.md`, `manifest.json` — Fixed G13 v2 handoff entrypoints.
- `src/` — Frozen certification, co-design, subarray decomposition, online probe compensation, and pure-stdlib verifier modules (12 files).
- `benchmarks/` — Reproducible benchmark scripts (`run_stage8_2d_benchmarks.py`, `run_patch_p0_benchmarks.py`, `run_stage9_final_paper.py`, `run_tsp_polish.py`).
- `tests/` — Negative tamper-resistance (`test_tamper_resistance.py`) and EM-T Stage 1 theory (`test_em_theory_benchmarks.py`) test suites.
- `docs/` — Research documentation (`THEORY.md`, `ALGORITHM.md`, `RESULTS.md`, `REPRODUCE.md`, `HANDOFF.md`, `AI_WRITING_HANDOFF.md`, `FIGURES_DATA_GUIDE.md`, `REVIEWER_DEFENSE_QA.md`) and structured `evidence/` indexes.
- `outputs_final_paper/` — Final audit logs, reports, lightweight verifiable certificate bundle, and `paper_plot_data/` (5 publication CSVs + `FINAL_PROJECT_MANIFEST.json`).
