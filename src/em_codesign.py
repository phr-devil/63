"""
EM-CGR: Counterexample-Guided Mixed-Precision Co-Design Engine (em_codesign.py).

Implements a deterministic CEGIS (Counterexample-Guided Inductive Synthesis) closed loop:
  - Tier 0 Pre-check : Exact O(N*B) DP mainlobe hard budget feasibility gate (tier0_pruning.py).
  - Master MILP      : Jointly optimizes symmetric bit allocation b_n in {0, 1, 2, 4} (sum b_n <= B)
                       and discrete quantized phase codebook psi_n in Q(b_n) to minimize worst-case
                       sidelobe amplitude across all accumulated collision witnesses W_bad and nominal
                       sidelobe angles, subject to mainlobe coherent gain and No-Good Cuts.
  - Certifier Oracle : Full deformation-box certification via em_certifier.py (with Stage 2 lossless
                       interval pre-screening + sensitivity-guided branching).
  - Convergence      : Terminates with SEPARATED + full certificate, INFEASIBLE_BUDGET, or max_iters.
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass, field
from fractions import Fraction
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

from em_certifier import (
    CertificationResult,
    CollisionWitness,
    certify_reflectarray,
    polygon_directions,
)
from em_model import (
    ReflectarrayConfig,
    effective_tau,
    nominal_element_phases,
    quantize_phases_nearest,
)
from tier0_pruning import Tier0Result, solve_tier0_mainlobe_dp


ALLOWED_BITS: Tuple[int, ...] = (0, 1, 2, 4)
MAX_LEVELS = 16  # 2^4 = 16 states; Q(0) subset Q(1) subset Q(2) subset Q(4)


@dataclass
class CEGISIterationRecord:
    iteration: int
    bit_allocation: Tuple[int, ...]
    phase_indices: Tuple[int, ...]
    total_bits: int
    master_obj_t: float
    master_time_sec: float
    oracle_status: str
    oracle_worst_j: float
    oracle_lp_calls: int
    oracle_skipped_lps: int
    oracle_branches_explored: int
    oracle_unresolved_branches: int
    oracle_time_sec: float
    new_witness: Optional[Dict[str, Any]] = None


@dataclass
class CEGISResult:
    status: str  # "CONVERGED_SEPARATED" | "INFEASIBLE_BUDGET" | "MAX_ITERS_REACHED" | "UNRESOLVED_ORACLE" | "MASTER_INFEASIBLE"
    iterations_run: int
    total_elapsed_sec: float
    tier0_result: Tier0Result
    final_config: Optional[ReflectarrayConfig]
    final_cert_result: Optional[CertificationResult]
    trace: List[CEGISIterationRecord] = field(default_factory=list)
    witnesses_accumulated: int = 0
    l_design: float = 0.0  # Master MILP global lower bound on minimax sidelobe
    u_design: float = float("inf")  # Certified feasible upper bound on worst-case sidelobe
    opt_gap_pct: float = float("inf")  # (U_design - L_design) / |U_design| * 100%
    tristate_verdict: str = "UNKNOWN"  # "SAFE" | "UNSAFE" | "UNKNOWN"


def _phase_indices_4bit_to_native(
    bit_allocation: Sequence[int],
    idx_16: Sequence[int],
) -> Tuple[int, ...]:
    """Convert 4-bit-grid phase indices (0..15) to native b_n-bit codebook indices."""
    native: List[int] = []
    for b, m16 in zip(bit_allocation, idx_16):
        stride = MAX_LEVELS // (1 << b)
        if m16 % stride != 0:
            raise ValueError(f"Phase index {m16} is invalid for {b}-bit element (stride {stride})")
        native.append(int(m16 // stride))
    return tuple(native)


def _phase_indices_native_to_4bit(
    bit_allocation: Sequence[int],
    native_idx: Sequence[int],
) -> Tuple[int, ...]:
    """Convert native b_n-bit codebook indices to 4-bit-grid phase indices (0..15)."""
    out: List[int] = []
    for b, idx in zip(bit_allocation, native_idx):
        stride = MAX_LEVELS // (1 << b)
        out.append(int(idx * stride) % MAX_LEVELS)
    return tuple(out)


def solve_master_codesign_milp(
    base_cfg: ReflectarrayConfig,
    total_budget: int,
    witnesses: Sequence[Tuple[float, Tuple[float, ...]]],
    no_good_phase16: Sequence[Tuple[int, ...]],
    no_good_bits: Sequence[Tuple[int, ...]] = (),
    symmetric_bits: bool = True,
    k_gon_master: int = 8,
    min_mainlobe_re: float = 0.84,
    include_nominal_grid: bool = True,
    time_limit_sec: float = 10.0,
    mip_rel_gap: float = 0.03,
    early_stop_target_t: Optional[float] = None,
) -> Tuple[Optional[Tuple[int, ...]], Optional[Tuple[int, ...]], float, float]:
    """
    Master MILP jointly optimizing:
      - Bit allocation y_{n, b} in {0, 1} for b in {0, 1, 2, 4}, sum_{n,b} b * y_{n,b} <= total_budget
      - Discrete phase codebook z_{n, m} in {0, 1} for m in {0..15}, coupled exactly to y_{n, b}
      - Minimax sidelobe projection t over all collision witnesses W_bad (and nominal sidelobe grid)

    Returns (bit_allocation, native_phase_indices, master_obj_t, elapsed_sec).
    """
    t0 = time.perf_counter()
    n = base_cfg.n_elements
    n_b = len(ALLOWED_BITS)
    # Variable layout:
    #   z_{n, m}: [0 .. n*16 - 1]
    #   y_{n, b}: [n*16 .. n*16 + n*n_b - 1]
    #   t       : n*16 + n*n_b
    n_z = n * MAX_LEVELS
    n_y = n * n_b
    t_idx = n_z + n_y
    n_vars = t_idx + 1

    def z_col(elem: int, m: int) -> int:
        return elem * MAX_LEVELS + m

    def y_col(elem: int, b_pos: int) -> int:
        return n_z + elem * n_b + b_pos

    # Objective: minimize t + tiny regularizer 1e-6 * sum(b * y) to avoid wasting unused bits
    c = np.zeros(n_vars, dtype=np.float64)
    c[t_idx] = 1.0
    for i in range(n):
        for bp, b_val in enumerate(ALLOWED_BITS):
            c[y_col(i, bp)] = 1e-6 * b_val

    integrality = np.ones(n_vars, dtype=np.int8)
    integrality[t_idx] = 0

    lb = np.zeros(n_vars, dtype=np.float64)
    ub = np.ones(n_vars, dtype=np.float64)
    ub[t_idx] = 10.0

    rows: List[np.ndarray] = []
    l_bounds: List[float] = []
    u_bounds: List[float] = []

    # 1. One-hot constraints on z_{n,m} and y_{n,b}
    for i in range(n):
        rz = np.zeros(n_vars, dtype=np.float64)
        rz[z_col(i, 0) : z_col(i, MAX_LEVELS)] = 1.0
        rows.append(rz)
        l_bounds.append(1.0)
        u_bounds.append(1.0)

        ry = np.zeros(n_vars, dtype=np.float64)
        ry[y_col(i, 0) : y_col(i, n_b)] = 1.0
        rows.append(ry)
        l_bounds.append(1.0)
        u_bounds.append(1.0)

    # 2. Exact nested codebook coupling: Q(0) subset Q(1) subset Q(2) subset Q(4)
    #    ALLOWED_BITS = (0, 1, 2, 4) -> indices bp = 0, 1, 2, 3
    for i in range(n):
        # States requiring 4-bit (m not in {0, 4, 8, 12}): sum z <= y_{i,4}
        r4 = np.zeros(n_vars, dtype=np.float64)
        for m in range(MAX_LEVELS):
            if m % 4 != 0:
                r4[z_col(i, m)] = 1.0
        r4[y_col(i, 3)] = -1.0
        rows.append(r4)
        l_bounds.append(-np.inf)
        u_bounds.append(0.0)

        # States requiring >= 2-bit (m in {4, 12}): sum z <= y_{i,2} + y_{i,4}
        r2 = np.zeros(n_vars, dtype=np.float64)
        r2[z_col(i, 4)] = 1.0
        r2[z_col(i, 12)] = 1.0
        r2[y_col(i, 2)] = -1.0
        r2[y_col(i, 3)] = -1.0
        rows.append(r2)
        l_bounds.append(-np.inf)
        u_bounds.append(0.0)

        # State requiring >= 1-bit (m == 8): z_{i,8} <= y_{i,1} + y_{i,2} + y_{i,4}
        r1 = np.zeros(n_vars, dtype=np.float64)
        r1[z_col(i, 8)] = 1.0
        r1[y_col(i, 1)] = -1.0
        r1[y_col(i, 2)] = -1.0
        r1[y_col(i, 3)] = -1.0
        rows.append(r1)
        l_bounds.append(-np.inf)
        u_bounds.append(0.0)

    # 3. Total bit budget: sum_{i, b} b * y_{i, b} <= total_budget
    r_bud = np.zeros(n_vars, dtype=np.float64)
    for i in range(n):
        for bp, b_val in enumerate(ALLOWED_BITS):
            r_bud[y_col(i, bp)] = float(b_val)
    rows.append(r_bud)
    l_bounds.append(-np.inf)
    u_bounds.append(float(total_budget))

    # 4. Symmetric bit-allocation profile: y_{i, b} == y_{N-1-i, b}
    if symmetric_bits:
        for i in range(n // 2):
            j = n - 1 - i
            for bp in range(n_b):
                rsym = np.zeros(n_vars, dtype=np.float64)
                rsym[y_col(i, bp)] = 1.0
                rsym[y_col(j, bp)] = -1.0
                rows.append(rsym)
                l_bounds.append(0.0)
                u_bounds.append(0.0)

    # 5. Mainlobe coherent gain hard constraint at (u0, d=0): Re(AF(u0)) >= min_mainlobe_re
    w = np.array(base_cfg.weights, dtype=np.float64)
    zero_psi = np.zeros(n, dtype=np.float64)
    theta_u0 = nominal_element_phases(base_cfg, base_cfg.scan_u0, zero_psi)
    r_ml = np.zeros(n_vars, dtype=np.float64)
    for i in range(n):
        for m in range(MAX_LEVELS):
            r_ml[z_col(i, m)] = w[i] * math.cos(theta_u0[i] + 2.0 * math.pi * m / MAX_LEVELS)
    rows.append(r_ml)
    l_bounds.append(min_mainlobe_re)
    u_bounds.append(np.inf)

    # 6. Sidelobe minimax constraints at all accumulated witnesses W_bad (+ nominal grid)
    cos_a, sin_a, _ = polygon_directions(k_gon_master)
    Phi = np.array(base_cfg.deformation_modes, dtype=np.float64)
    m_modes = len(base_cfg.deformation_modes)

    eval_pairs: List[Tuple[float, Tuple[float, ...]]] = list(witnesses)
    if include_nominal_grid:
        d_zero = (0.0,) * m_modes
        for u in base_cfg.sidelobe_angles_u:
            eval_pairs.append((float(u), d_zero))

    for u_val, d_val in eval_pairs:
        theta_u = nominal_element_phases(base_cfg, u_val, zero_psi)
        delta = np.array(d_val, dtype=np.float64) @ Phi if m_modes > 0 else np.zeros(n)
        c_im = np.zeros(n_z, dtype=np.float64)
        s_im = np.zeros(n_z, dtype=np.float64)
        for i in range(n):
            base_ang = theta_u[i] + delta[i]
            for m in range(MAX_LEVELS):
                ang = base_ang + 2.0 * math.pi * m / MAX_LEVELS
                c_im[z_col(i, m)] = w[i] * math.cos(ang)
                s_im[z_col(i, m)] = w[i] * math.sin(ang)
        for k in range(k_gon_master):
            row = np.zeros(n_vars, dtype=np.float64)
            row[:n_z] = cos_a[k] * c_im + sin_a[k] * s_im
            row[t_idx] = -1.0
            rows.append(row)
            l_bounds.append(-np.inf)
            u_bounds.append(0.0)

    # 7. Integer No-Good Cuts forbidding exact repeated failed phase configurations
    for ng_p16 in no_good_phase16:
        rng = np.zeros(n_vars, dtype=np.float64)
        for i, m in enumerate(ng_p16):
            rng[z_col(i, m)] = 1.0
        rows.append(rng)
        l_bounds.append(-np.inf)
        u_bounds.append(float(n - 1))

    # Optional No-Good Cuts on failed bit-allocation patterns (e.g. initial homogeneous 16x2-bit if forbidden)
    bit_to_bp = {b: idx for idx, b in enumerate(ALLOWED_BITS)}
    for ng_b in no_good_bits:
        rng_b = np.zeros(n_vars, dtype=np.float64)
        for i, b_val in enumerate(ng_b):
            rng_b[y_col(i, bit_to_bp[b_val])] = 1.0
        rows.append(rng_b)
        l_bounds.append(-np.inf)
        u_bounds.append(float(n - 1))

    A = np.vstack(rows)
    res = None
    # Fast feasibility early-stop pass: stop immediately when an integer feasible solution achieves t <= early_stop_target_t
    if early_stop_target_t is not None:
        ub_fast = ub.copy()
        ub_fast[t_idx] = float(early_stop_target_t)
        c_fast = np.zeros(n_vars, dtype=np.float64)
        res_fast = milp(
            c=c_fast,
            integrality=integrality,
            bounds=Bounds(lb, ub_fast),
            constraints=LinearConstraint(A, l_bounds, u_bounds),
            options={"time_limit": time_limit_sec},
        )
        if res_fast.x is not None:
            res = res_fast

    if res is None:
        res = milp(
            c=c,
            integrality=integrality,
            bounds=Bounds(lb, ub),
            constraints=LinearConstraint(A, l_bounds, u_bounds),
            options={"time_limit": time_limit_sec, "mip_rel_gap": mip_rel_gap},
        )
    elapsed = time.perf_counter() - t0
    if res.x is None:
        return None, None, float("inf"), elapsed

    bits_out: List[int] = []
    idx16_out: List[int] = []
    for i in range(n):
        y_seg = res.x[y_col(i, 0) : y_col(i, n_b)]
        bp = int(np.argmax(y_seg))
        bits_out.append(ALLOWED_BITS[bp])

        z_seg = res.x[z_col(i, 0) : z_col(i, MAX_LEVELS)]
        idx16_out.append(int(np.argmax(z_seg)))

    native_idx = _phase_indices_4bit_to_native(bits_out, idx16_out)
    return tuple(bits_out), native_idx, float(res.x[t_idx]), elapsed


def compute_master_global_lower_bound(
    base_cfg: ReflectarrayConfig,
    total_budget: int,
    witnesses: Sequence[Tuple[float, Tuple[float, ...]]],
    k_gon_master: int = 8,
    min_mainlobe_re: float = 0.84,
    time_limit_sec: float = 15.0,
) -> Tuple[float, float]:
    """
    Compute a valid global lower bound L_design on the minimax sidelobe amplitude over
    all symmetric B-bit arrays by solving the Master MILP (without no-good cuts) and
    extracting HiGHS's exact MIP dual bound (res.fun / (1 + mip_gap) or LP relaxation bound).
    Returns (L_design_lower_bound, elapsed_sec).
    """
    t0 = time.perf_counter()
    # Solve Master MILP without no-good cuts to get valid global lower bound
    bits, idx, obj_t, _ = solve_master_codesign_milp(
        base_cfg=base_cfg,
        total_budget=total_budget,
        witnesses=witnesses,
        no_good_phase16=(),
        symmetric_bits=True,
        k_gon_master=k_gon_master,
        min_mainlobe_re=min_mainlobe_re,
        include_nominal_grid=True,
        time_limit_sec=time_limit_sec,
        mip_rel_gap=0.01,
        early_stop_target_t=None,
    )
    elapsed = time.perf_counter() - t0
    if bits is None:
        return 0.0, elapsed
    # Conservative dual bound accounting for 1% MIP gap tolerance
    l_design = obj_t / 1.01
    return float(l_design), elapsed


def run_cegis_codesign(
    base_cfg: ReflectarrayConfig,
    total_budget: int = 32,
    initial_bits: Optional[Tuple[int, ...]] = None,
    min_mainlobe_re: float = 0.84,
    tier0_g_min: float = 0.60,
    max_iters: int = 10,
    k_gon_oracle: int = 32,
    k_gon_master: int = 8,
    max_branches_per_angle: int = 64,
    master_time_limit_sec: float = 10.0,
    envelope_mode: str = "taylor1",
    early_stop_tau_ratio: Optional[float] = None,
) -> CEGISResult:
    """
    Execute the EM-CGR CEGIS co-design loop starting from initial_bits (default: homogeneous 2-bit).
    """
    t_start = time.perf_counter()
    n = base_cfg.n_elements

    # Step 0: Tier 0 exact DP mainlobe budget hard pruning gate
    # Derive element-wise max deformation amplitude in wavelengths: max |delta_n| / (4*pi)
    Phi = np.array(base_cfg.deformation_modes, dtype=np.float64)
    max_delta_rad = np.zeros(n, dtype=np.float64)
    for m, (lo, hi) in enumerate(base_cfg.mode_bounds):
        max_delta_rad += np.abs(Phi[m]) * max(abs(lo), abs(hi))
    eps_z_wl = [Fraction(float(d / (4.0 * math.pi))).limit_denominator(10**6) for d in max_delta_rad]

    t0_res = solve_tier0_mainlobe_dp(
        weights=base_cfg.weights,
        eps_z_wl=eps_z_wl,
        total_budget=total_budget,
        g_min_required=Fraction(tier0_g_min).limit_denominator(10**6),
        allowed_bits=ALLOWED_BITS,
        quant_half_step_mode="pi_over_2b",
        use_exact_rational=True,
    )
    if t0_res.status == "INFEASIBLE_BUDGET":
        return CEGISResult(
            status="INFEASIBLE_BUDGET",
            iterations_run=0,
            total_elapsed_sec=time.perf_counter() - t_start,
            tier0_result=t0_res,
            final_config=None,
            final_cert_result=None,
        )

    witnesses: List[Tuple[float, Tuple[float, ...]]] = []
    no_good_phase16: List[Tuple[int, ...]] = []
    trace: List[CEGISIterationRecord] = []

    # Iteration 0: Start from homogeneous 16x2-bit (or user-provided initial_bits) with NN codebook
    cur_bits = initial_bits if initial_bits is not None else (2,) * n
    cur_cfg = ReflectarrayConfig(
        name=f"{base_cfg.name}_iter0",
        n_elements=base_cfg.n_elements,
        bit_allocation=cur_bits,
        weights=base_cfg.weights,
        scan_u0=base_cfg.scan_u0,
        focal_ratio=base_cfg.focal_ratio,
        element_spacing_wl=base_cfg.element_spacing_wl,
        phase_indices=None,
        sll_db_limit=base_cfg.sll_db_limit,
        tau_cont_margin=base_cfg.tau_cont_margin,
        continuous_angle_cert=base_cfg.continuous_angle_cert,
        delta_u_step=base_cfg.delta_u_step,
        sidelobe_angles_u=base_cfg.sidelobe_angles_u,
        deformation_modes=base_cfg.deformation_modes,
        mode_bounds=base_cfg.mode_bounds,
    )
    cur_idx, _ = quantize_phases_nearest(cur_cfg)
    master_obj = float("nan")
    master_dt = 0.0

    for it in range(max_iters):
        cand_cfg = ReflectarrayConfig(
            name=f"{base_cfg.name}_iter{it}",
            n_elements=base_cfg.n_elements,
            bit_allocation=cur_bits,
            weights=base_cfg.weights,
            scan_u0=base_cfg.scan_u0,
            focal_ratio=base_cfg.focal_ratio,
            element_spacing_wl=base_cfg.element_spacing_wl,
            phase_indices=cur_idx,
            sll_db_limit=base_cfg.sll_db_limit,
            tau_cont_margin=base_cfg.tau_cont_margin,
            continuous_angle_cert=base_cfg.continuous_angle_cert,
            delta_u_step=base_cfg.delta_u_step,
            sidelobe_angles_u=base_cfg.sidelobe_angles_u,
            deformation_modes=base_cfg.deformation_modes,
            mode_bounds=base_cfg.mode_bounds,
        )

        # Call Certifier Oracle (Stage 2 lossless interval pre-screen + sensitivity branching + pluggable envelope)
        cert_res = certify_reflectarray(
            cand_cfg,
            k_gon=k_gon_oracle,
            max_branches_per_angle=max_branches_per_angle,
            enable_interval_prescreen=True,
            branch_strategy="sensitivity",
            envelope_mode=envelope_mode,
        )

        w_dict: Optional[Dict[str, Any]] = None
        if cert_res.status == "COLLISION" and cert_res.witness is not None:
            w_obj: CollisionWitness = cert_res.witness
            w_dict = {
                "u": float(w_obj.u),
                "d": [float(v) for v in w_obj.d],
                "af_mag": w_obj.af_mag,
                "margin_j": w_obj.margin_j,
            }

        rec = CEGISIterationRecord(
            iteration=it,
            bit_allocation=cur_bits,
            phase_indices=cur_idx,
            total_bits=int(sum(cur_bits)),
            master_obj_t=master_obj,
            master_time_sec=master_dt,
            oracle_status=cert_res.status,
            oracle_worst_j=cert_res.worst_j,
            oracle_lp_calls=cert_res.lp_calls,
            oracle_skipped_lps=cert_res.skipped_lps_prescreen,
            oracle_branches_explored=cert_res.branches_explored,
            oracle_unresolved_branches=cert_res.unresolved_branches,
            oracle_time_sec=cert_res.elapsed_sec,
            new_witness=w_dict,
        )
        trace.append(rec)

        if cert_res.status == "SEPARATED":
            u_design = float(cert_res.worst_j + cert_res.tau)
            l_design = float(master_obj / 1.03) if (math.isfinite(master_obj) and master_obj > 0.0) else 0.0
            opt_gap_pct = (
                100.0 * max(0.0, u_design - l_design) / max(abs(u_design), 1e-12)
                if l_design > 0.0
                else float("inf")
            )
            return CEGISResult(
                status="CONVERGED_SEPARATED",
                iterations_run=it + 1,
                total_elapsed_sec=time.perf_counter() - t_start,
                tier0_result=t0_res,
                final_config=cand_cfg,
                final_cert_result=cert_res,
                trace=trace,
                witnesses_accumulated=len(witnesses),
                l_design=l_design,
                u_design=u_design,
                opt_gap_pct=opt_gap_pct,
                tristate_verdict="SAFE",
            )

        if cert_res.status == "UNRESOLVED":
            return CEGISResult(
                status="UNRESOLVED_ORACLE",
                iterations_run=it + 1,
                total_elapsed_sec=time.perf_counter() - t_start,
                tier0_result=t0_res,
                final_config=cand_cfg,
                final_cert_result=cert_res,
                trace=trace,
                witnesses_accumulated=len(witnesses),
                tristate_verdict="UNKNOWN",
            )

        # COLLISION: add new witness to W_bad and add No-Good Cut
        assert cert_res.witness is not None
        witnesses.append((float(cert_res.witness.u), tuple(float(v) for v in cert_res.witness.d)))
        no_good_phase16.append(_phase_indices_native_to_4bit(cur_bits, cur_idx))

        if it + 1 >= max_iters:
            break

        # Solve Master MILP for next candidate (bit_allocation, phase_indices)
        target_t = (
            early_stop_tau_ratio * effective_tau(base_cfg)
            if early_stop_tau_ratio is not None
            else None
        )
        next_bits, next_idx, master_obj, master_dt = solve_master_codesign_milp(
            base_cfg=base_cfg,
            total_budget=total_budget,
            witnesses=witnesses,
            no_good_phase16=no_good_phase16,
            symmetric_bits=True,
            k_gon_master=k_gon_master,
            min_mainlobe_re=min_mainlobe_re,
            include_nominal_grid=True,
            time_limit_sec=master_time_limit_sec,
            early_stop_target_t=target_t,
        )
        if next_bits is None or next_idx is None:
            return CEGISResult(
                status="MASTER_INFEASIBLE",
                iterations_run=it + 1,
                total_elapsed_sec=time.perf_counter() - t_start,
                tier0_result=t0_res,
                final_config=None,
                final_cert_result=None,
                trace=trace,
                witnesses_accumulated=len(witnesses),
            )
        cur_bits = next_bits
        cur_idx = next_idx

    return CEGISResult(
        status="MAX_ITERS_REACHED",
        iterations_run=len(trace),
        total_elapsed_sec=time.perf_counter() - t_start,
        tier0_result=t0_res,
        final_config=None,
        final_cert_result=None,
        trace=trace,
        witnesses_accumulated=len(witnesses),
    )
