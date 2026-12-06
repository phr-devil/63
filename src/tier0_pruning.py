"""
Tier 0 Mainlobe Budget Hard Pruning (tier0_pruning.py).

Solves the exact discrete bit-allocation upper bound for worst-case mainlobe coherent gain:
    G_max(B) = max_{sum_n b_n <= B, b_n in allowed_bits}  sum_{n=1}^N w_n * cos(bar_theta_{n,0}(b_n))

Properties:
  - Exact O(N * B * |allowed_bits|) Dynamic Programming (no Taylor approximations,
    no empirical linear weighting coefficients).
  - Supports exact rational outward upper bound cos_hi(bar_theta) via verify_em's
    provably sound interval arithmetic so pruning (INFEASIBLE_BUDGET) has ZERO false pruning.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from fractions import Fraction
from typing import Callable, Optional, Sequence, Tuple

from verify_em import PI_HI, PI_LO, cos_sin_interval, interval_scale


@dataclass(frozen=True)
class Tier0Result:
    status: str  # "FEASIBLE_BUDGET" | "INFEASIBLE_BUDGET"
    total_budget: int
    n_elements: int
    g_min_required: float
    g_max_achievable: float
    margin: float
    optimal_bit_allocation: Tuple[int, ...]
    exact_rational_pruned: bool


def default_phase_error_bound_iv(
    b_n: int,
    eps_z_wl: Fraction,
    quant_half_step_mode: str = "pi_over_2b",
) -> Tuple[Fraction, Fraction]:
    """
    Exact rational interval for worst-case mainlobe phase error bar_theta_{n,0}(b_n):
      - quant_half_step_mode == "pi_over_2b"  : pi / 2^{b_n} + 4*pi*|eps_z|  (standard [0, 2pi) quantizer)
      - quant_half_step_mode == "pi_over_2b1" : pi / 2^{b_n + 1} + 4*pi*|eps_z| (EM-T Stage 1 half-range model)
    For b_n == 0, quantization error is pi (or pi/2 in half-range mode).
    """
    if quant_half_step_mode == "pi_over_2b":
        q_coeff = Fraction(1, 1 << b_n)
    elif quant_half_step_mode == "pi_over_2b1":
        q_coeff = Fraction(1, 1 << (b_n + 1))
    else:
        raise ValueError(f"Unknown quant_half_step_mode: {quant_half_step_mode}")

    total_pi_coeff = q_coeff + 4 * abs(eps_z_wl)
    return interval_scale(total_pi_coeff, (PI_LO, PI_HI))


def _cos_upper_bound_exact(bar_theta_iv: Tuple[Fraction, Fraction]) -> Fraction:
    """
    Provably sound upper bound on cos(bar_theta) for bar_theta >= 0.
    If bar_theta_lo >= pi, cos(bar_theta) could be as low as -1, but worst-case
    mainlobe degradation uses cos(min(bar_theta, pi)); since cos is decreasing on [0, pi],
    cos(bar_theta) <= cos_hi(bar_theta_lo).
    """
    th_lo = min(bar_theta_iv[0], PI_LO)
    c_iv, _ = cos_sin_interval((th_lo, th_lo))
    return c_iv[1]


def solve_tier0_mainlobe_dp(
    weights: Sequence[Fraction | float],
    eps_z_wl: Sequence[Fraction | float],
    total_budget: int,
    g_min_required: Fraction | float,
    allowed_bits: Sequence[int] = (0, 1, 2, 4),
    quant_half_step_mode: str = "pi_over_2b",
    use_exact_rational: bool = True,
    custom_phase_bound_fn: Optional[Callable[[int, int], Tuple[Fraction, Fraction]]] = None,
) -> Tier0Result:
    """
    Exact O(N * B * |allowed_bits|) DP solver for Tier 0 mainlobe budget feasibility.

    Parameters
    ----------
    weights : element amplitude weights w_n > 0 (Fraction or float)
    eps_z_wl : element-wise surface height error bound |eps_z_n| in wavelengths
    total_budget : total integer bit budget B >= 0
    g_min_required : hard minimum worst-case mainlobe coherent gain G_min
    allowed_bits : discrete bit options per element (e.g. (0, 1, 2, 4) or (1, 2, 4))
    quant_half_step_mode : "pi_over_2b" or "pi_over_2b1"
    use_exact_rational : if True, executes DP in exact Fraction arithmetic with outward cos_hi
                         for 100% sound pruning; if False, uses float64 math.cos (still exact DP, no Taylor).
    """
    n = len(weights)
    if len(eps_z_wl) != n:
        raise ValueError("weights and eps_z_wl must have the same length")
    if total_budget < 0:
        raise ValueError("total_budget must be non-negative")
    bits_sorted = tuple(sorted(set(int(b) for b in allowed_bits)))

    # Precompute exact per-element contributions v[i][b] = w_i * cos(bar_theta_{i,0}(b))
    if use_exact_rational:
        w_q = [w if isinstance(w, Fraction) else Fraction(w).limit_denominator(10**9) for w in weights]
        ez_q = [e if isinstance(e, Fraction) else Fraction(e).limit_denominator(10**9) for e in eps_z_wl]
        g_min_q = (
            g_min_required
            if isinstance(g_min_required, Fraction)
            else Fraction(g_min_required).limit_denominator(10**9)
        )

        # DP table: dp[b_used] = best exact Fraction gain, None means unreachable
        dp: list[Optional[Fraction]] = [None] * (total_budget + 1)
        dp[0] = Fraction(0)
        choice_table: list[list[int]] = [[-1] * (total_budget + 1) for _ in range(n)]

        for i in range(n):
            contrib = {}
            for b in bits_sorted:
                th_iv = (
                    custom_phase_bound_fn(i, b)
                    if custom_phase_bound_fn is not None
                    else default_phase_error_bound_iv(b, ez_q[i], quant_half_step_mode)
                )
                contrib[b] = w_q[i] * _cos_upper_bound_exact(th_iv)

            next_dp: list[Optional[Fraction]] = [None] * (total_budget + 1)
            for c in range(total_budget + 1):
                best_val: Optional[Fraction] = None
                best_b = -1
                for b in bits_sorted:
                    if b <= c and dp[c - b] is not None:
                        cand = dp[c - b] + contrib[b]
                        if best_val is None or cand > best_val:
                            best_val = cand
                            best_b = b
                next_dp[c] = best_val
                choice_table[i][c] = best_b
            dp = next_dp

        best_c = -1
        best_total: Optional[Fraction] = None
        for c in range(total_budget + 1):
            if dp[c] is not None and (best_total is None or dp[c] > best_total):
                best_total = dp[c]
                best_c = c

        if best_total is None:
            return Tier0Result(
                status="INFEASIBLE_BUDGET",
                total_budget=total_budget,
                n_elements=n,
                g_min_required=float(g_min_q),
                g_max_achievable=-float("inf"),
                margin=-float("inf"),
                optimal_bit_allocation=(),
                exact_rational_pruned=True,
            )

        # Backtrack optimal bit allocation
        alloc = [0] * n
        cur_c = best_c
        for i in range(n - 1, -1, -1):
            b_sel = choice_table[i][cur_c]
            alloc[i] = b_sel
            cur_c -= b_sel

        feasible = best_total >= g_min_q
        return Tier0Result(
            status="FEASIBLE_BUDGET" if feasible else "INFEASIBLE_BUDGET",
            total_budget=total_budget,
            n_elements=n,
            g_min_required=float(g_min_q),
            g_max_achievable=float(best_total),
            margin=float(best_total - g_min_q),
            optimal_bit_allocation=tuple(alloc),
            exact_rational_pruned=True,
        )

    # Float64 exact DP path (no Taylor approximation)
    w_f = [float(w) for w in weights]
    ez_f = [float(e) for e in eps_z_wl]
    g_min_f = float(g_min_required)
    neg_inf = -float("inf")
    dp_f = [neg_inf] * (total_budget + 1)
    dp_f[0] = 0.0
    choice_f: list[list[int]] = [[-1] * (total_budget + 1) for _ in range(n)]

    for i in range(n):
        contrib_f = {}
        for b in bits_sorted:
            if quant_half_step_mode == "pi_over_2b":
                th = math.pi / (1 << b) + 4.0 * math.pi * abs(ez_f[i])
            else:
                th = math.pi / (1 << (b + 1)) + 4.0 * math.pi * abs(ez_f[i])
            contrib_f[b] = w_f[i] * math.cos(min(th, math.pi))

        next_dp_f = [neg_inf] * (total_budget + 1)
        for c in range(total_budget + 1):
            best_v = neg_inf
            best_b = -1
            for b in bits_sorted:
                if b <= c and dp_f[c - b] > neg_inf:
                    cand = dp_f[c - b] + contrib_f[b]
                    if cand > best_v:
                        best_v = cand
                        best_b = b
            next_dp_f[c] = best_v
            choice_f[i][c] = best_b
        dp_f = next_dp_f

    best_c = max(range(total_budget + 1), key=lambda c: dp_f[c])
    best_total_f = dp_f[best_c]
    if best_total_f == neg_inf:
        return Tier0Result(
            status="INFEASIBLE_BUDGET",
            total_budget=total_budget,
            n_elements=n,
            g_min_required=g_min_f,
            g_max_achievable=neg_inf,
            margin=neg_inf,
            optimal_bit_allocation=(),
            exact_rational_pruned=False,
        )

    alloc_f = [0] * n
    cur_c = best_c
    for i in range(n - 1, -1, -1):
        b_sel = choice_f[i][cur_c]
        alloc_f[i] = b_sel
        cur_c -= b_sel

    feasible = best_total_f >= g_min_f
    return Tier0Result(
        status="FEASIBLE_BUDGET" if feasible else "INFEASIBLE_BUDGET",
        total_budget=total_budget,
        n_elements=n,
        g_min_required=g_min_f,
        g_max_achievable=best_total_f,
        margin=best_total_f - g_min_f,
        optimal_bit_allocation=tuple(alloc_f),
        exact_rational_pruned=False,
    )
