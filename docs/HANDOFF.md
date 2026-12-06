# Collaborator Handoff & Continuation Guide (`docs/HANDOFF.md`)

**Project**: Project 63 — Reconfigurable Reflectarray (RIS) Deterministic Certification & Mixed-Precision Co-Design  
**Source Commit**: `f67b1a090c08ba6de34fc3bf8b47f58757d87f4f` (`v1.0-tsp-freeze`)  
**Manuscript ID**: `NOT_ASSIGNED`  
**Companion Writing & Defense Docs**: `docs/AI_WRITING_HANDOFF.md` (notation table, unified benchmark table, writing red lines) and `docs/REVIEWER_DEFENSE_QA.md` (4 reviewer defense Q&As).

---

## 1. Current Valid State (Frozen Snapshot)

- **Repository & Branch Isolation**:
  - Remote: `https://github.com/phr-devil/63`
  - **Active Project 63 Branch**: `em-reflectarray-v1.0-tsp` (frozen tag `v1.0-tsp-freeze`).
  - **CRITICAL ISOLATION RULE**: `origin/main` in `phr-devil/63` hosts an unrelated frozen tactile project (`CT-Shield v1.0`). Do **not** merge into or overwrite `origin/main`. Always reference Project 63 by its fixed commit URL (`https://github.com/phr-devil/63/tree/<SHA>`) or branch `em-reflectarray-v1.0-tsp`.
- **Completed & Frozen**:
  - Full algorithmic stack (`src/*.py`, 12 files): 1D/2D reflectarray physics, rotated 1D hull (`S2A`), 2nd-order Peano continuous solid-angle deduction (`S2B`), inflection-split lossy annular hull (`S4A`), correlation-preserving Joint SLL (`Patch-P0`), subarray weak dual decomposition (`EM-U7`), online sparse probe compensation + certified degraded power backoff (`EM-U8` + `TSP-Polish`), EM-CGR mixed-precision co-design with global `OptGap`, and pure-stdlib exact rational verifier (`verify_em.py`).
  - Verification & publication artifacts: 4/4 unit/tamper tests passing (including 6/6 tamper rejection), `certificates_stage9_lite.json` passing `verify_em.py` (`ALL PASS`), 5 publication CSVs in `outputs_final_paper/paper_plot_data/` with SHA-256 manifest.
- **Not Yet Completed**:
  - IEEE TSP LaTeX manuscript drafting and vector figure rendering from the 5 CSVs.
  - Standalone formal proof appendix (`.tex` or Coq/Lean) bundled inside the repo.
  - Full-wave EM (HFSS/CST) or physical hardware validation (out of scope for `v1.0-tsp-freeze`).
  - Independent Linux/macOS environment reproduction.

---

## 2. Key Historical Decisions & Failure Lessons

1. **Patch-P0 Mathematical Closure (Inscribed Polygon + Joint SLL + Inflection Split)**:
   - *Lesson*: Early independent mainlobe/sidelobe bounding lost `1.016 dB` of tightness on 8-element arrays because it ignored shared $(\mathbf{d}, \boldsymbol{\rho})$ phase correlation, and constant-bias lossy relaxation wasted hull tightness.
   - *Decision*: Unified into correlation-preserving per-element phasor combination (`src/joint_sll_certifier.py`), inflection-split lossy hull (`+64.6%` tighter), and inscribed-circle contraction $\cos(\pi/K)$, cutting the 8-element gap to `0.151 dB`.
2. **TSP-Polish 1,024-Element Gap Diagnosis (`9.138 dB -> 0.410 dB`)**:
   - *Lesson*: Comparing a worst-case adversarial loss certificate (`-20.021 dB`) against random i.i.d. loss Monte Carlo (`-29.159 dB`) created a misleading `9.138 dB` gap (`8.00 dB` sampling blind spot).
   - *Decision*: Switched physical baseline to coherent adversarial loss (`-21.158 dB`), refined angular grid to $\Delta u = 0.002$, and ablated `4 × 256` subarrays to reach `-20.748 dB` (`0.410 dB` gap, `0.852 s`).
3. **TSP-Polish Certified Degraded Mode (`SAFE_ABSTENTION`)**:
   - *Lesson*: Reverting to an uncompensated codebook during probe occlusion could still violate the sidelobe mask under strong thermal deformation.
   - *Decision*: Added deterministic transmit power backoff $\alpha_{\text{pwr}} = 0.6640$ (`-1.78 dB`) to strictly preserve the `-20.0 dB` absolute sidelobe mask (`-39.06 dB` worst-case).
4. **DOA No-Go Exclusion**:
   - *Decision*: Excluded the earlier exploratory DOA No-Go theorem from the main paper theorem set; retained only the empirical aperture CRLB Pareto proxy in `fig1_doa_gain_pareto.csv`.
5. **Legacy Workspace Isolation**:
   - All historical stage logs and large certificate JSONs (`outputs_stage1..8`, `outputs_patch_p0`, `outputs_tsp_polish`) remain frozen and read-only in the author's local archive (`em_reflectarray_cert`), isolated from this clean GitHub release.

---

## 3. Known Gaps & Vulnerabilities (See `manifest.json -> known_gaps`)

- `GAP-01` (**High / Scope**): No full-wave EM (HFSS/CST) simulation or anechoic chamber hardware test; mutual coupling is verified only against passive operator norm bounds and synthetic passive matrices $\mathbf{M}_{64}, \mathbf{M}_{1024}$.
- `GAP-02` (**Medium / Access**): Default branch `origin/main` on `phr-devil/63` points to a different frozen project; recipients MUST use the fixed commit URL or `em-reflectarray-v1.0-tsp` branch.
- `GAP-03` (**Medium / Theory**): No standalone `.tex` proof appendix or mechanized Coq/Lean proof is bundled in this repository; proofs are summarized in `docs/THEORY.md` and instance-verified by `src/verify_em.py`.
- `GAP-04` (**Low / Artifacts**): Full Stage 8 (~58 MB) and Patch-P0 (~18 MB) certificate JSONs are omitted from GitHub due to size; reproducible locally via `benchmarks/`.
- `GAP-05` (**Low / Portability**): Only verified on Windows (`Python 3.12.10`, `numpy 2.5.4`, `scipy 1.18.1`); Linux/macOS reproduction not yet run.

---

## 4. Recommended Next Tasks & Acceptance Criteria

| Priority | Next Task | Concrete Acceptance Criteria |
| :---: | :--- | :--- |
| P1 | Draft IEEE TSP manuscript & render Figs. 1–5 from `outputs_final_paper/paper_plot_data/*.csv` | All numbers match `docs/AI_WRITING_HANDOFF.md` and `docs/RESULTS.md` with zero violations of the 4 Writing Red Lines; all theorem proofs written in full LaTeX matching `docs/THEORY.md`. |
| P2 | Independent cross-OS reproduction (Linux/macOS) | Fresh checkout of `em-reflectarray-v1.0-tsp` passes `python -m unittest discover -s tests -v` (4/4 OK) and `python src/verify_em.py outputs_final_paper/certificates_stage9_lite.json ...` (`ALL PASS`). |
| P3 (Optional) | Full-wave EM (HFSS/CST) coupling matrix export | Extract realistic passive S-parameter coupling matrix $\mathbf{M}_{\text{EM}}$, verify $\|\mathbf{M}_{\text{EM}}\|_2 \le 1$ and $\|\mathbf{M}_{\text{EM}} - \mathbf{I}\|_2$, and cross-check against `certify_joint_sll_2d`. |

*(Note: No author contribution split, institutional affiliation, or submission approval records are fabricated here; those must be supplied by the human authors.)*
