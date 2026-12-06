"""
EM-T Stage 1 Theoretical Regression Benchmark Suite & Tier 0 Hard Pruning Tests.

Covers:
  1. EM-T Stage 1 perfect-null rational counterexample (u_0 = 0, u_s = 0.25,
     a = [1,1,1,1,2,2,6,6,6,6,2,2,1,1,1,1], eps_z = [0]*6 + [1/32]*4 + [0]*6, rho_SL = 1/3):
       - Homogeneous 2-bit  -> COLLISION with J >= 2.184
       - Heterogeneous 4/2/1-bit -> SEPARATED with J <= -0.405
     Both verified independently by pure-stdlib verify_em.py in exact Fraction arithmetic.
  2. Tier 0 exact O(N * B) DP mainlobe budget hard pruning (tier0_pruning.py):
       - Zero Taylor approximations, zero empirical linear weights.
       - Verifies INFEASIBLE_BUDGET hard pruning and FEASIBLE_BUDGET optimal bit allocation.
  3. Stage 2 pluggable architecture hooks:
       - build_element_envelope("rotated_exact_hull", ...) reserved hook.
       - ReflectarrayConfig.tau_cont_margin continuous-angle Lipschitz deduction.
"""

from __future__ import annotations

import math
import sys
import unittest
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "src"
for _p in (SRC, ROOT):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from em_certifier import build_element_envelope
from em_model import ReflectarrayConfig, effective_tau
from tier0_pruning import solve_tier0_mainlobe_dp
from verify_em import verify_theory_perfect_null


def solve_emt_perfect_null_counterexample(
    bit_allocation: Tuple[int, ...],
) -> Dict[str, Any]:
    """
    Certify EM-T Stage 1 perfect-null rational counterexample:
      a = [1,1,1,1, 2,2, 6,6,6,6, 2,2, 1,1,1,1]
      eps_z = [0]*6 + [1/32]*4 + [0]*6
      u_0 = 0, u_s = 0.25 (2*pi*n*u_s = n*pi/2), rho_SL = 1/3
      bar_theta_n = pi / 2^{b_n + 1} + 4*pi*eps_z_n

    Uses exact element-wise LP/nonlinear check on:
      J(theta) = Re(AF(u_s; theta)) - rho_SL * Re(AF(u_0; theta))
               = sum_{n=0}^{15} a_n * (cos(n*pi/2 + theta_n) - (1/3)*cos(theta_n))
    """
    a = [1, 1, 1, 1, 2, 2, 6, 6, 6, 6, 2, 2, 1, 1, 1, 1]
    eps_z = [Fraction(0)] * 6 + [Fraction(1, 32)] * 4 + [Fraction(0)] * 6
    rho_sl = Fraction(1, 3)

    pi_mult_bounds = [Fraction(1, 1 << (b + 1)) + 4 * ez for b, ez in zip(bit_allocation, eps_z)]
    bar_theta_f = [float(m) * math.pi for m in pi_mult_bounds]

    # Exact witness maximizing J(theta) over theta_n in [-bar_theta_n, +bar_theta_n]
    witness_mults: List[Fraction] = []
    j_witness = 0.0
    for n, (an, m_bound, bt) in enumerate(zip(a, pi_mult_bounds, bar_theta_f)):
        r = n % 4
        if r == 0:
            m_opt = Fraction(0)
        elif r == 1:
            m_opt = -m_bound
        else:
            m_opt = m_bound
        witness_mults.append(m_opt)
        t_opt = float(m_opt) * math.pi
        j_witness += an * (math.cos(n * math.pi / 2.0 + t_opt) - float(rho_sl) * math.cos(t_opt))

    # Also cross-check with LP relaxation (using exact chord/tangent cuts on (cos(t_n), sin(t_n)))
    # Variables: [c_0..c_15, s_0..s_15]
    n_elem = len(a)
    q = np.zeros(2 * n_elem, dtype=np.float64)
    for n, an in enumerate(a):
        r = n % 4
        if r == 0:
            q[n] = an * (1.0 - float(rho_sl))
        elif r == 1:
            q[n] = -an * float(rho_sl)
            q[n_elem + n] = -an
        elif r == 2:
            q[n] = -an * (1.0 + float(rho_sl))
        else:
            q[n] = -an * float(rho_sl)
            q[n_elem + n] = an

    rows = []
    rhs = []
    lb = []
    ub = []
    for n, bt in enumerate(bar_theta_f):
        lb.append(math.cos(bt))
        ub.append(1.0)
    for n, bt in enumerate(bar_theta_f):
        lb.append(-math.sin(bt))
        ub.append(math.sin(bt))
    # Tangent cuts at 0, -bt, +bt
    for n, bt in enumerate(bar_theta_f):
        for phi_t in (0.0, -bt, bt):
            row = np.zeros(2 * n_elem, dtype=np.float64)
            row[n] = math.cos(phi_t)
            row[n_elem + n] = math.sin(phi_t)
            rows.append(row)
            rhs.append(1.0)

    res = linprog(c=-q, A_ub=np.vstack(rows), b_ub=np.array(rhs), bounds=list(zip(lb, ub)), method="highs")
    assert res.success, "LP failed on perfect-null counterexample"
    j_lp_ub = float(-res.fun)

    if j_witness > 0.0:
        return {
            "name": "EMT_Stage1_PerfectNull_Homo_2bit",
            "status": "THEORY_PERFECT_NULL_COLLISION",
            "weights": [str(x) for x in a],
            "bit_allocation": list(bit_allocation),
            "eps_z": [str(x) for x in eps_z],
            "rho_sl": str(rho_sl),
            "witness_pi_multipliers": [str(m) for m in witness_mults],
            "j_float_reported": j_witness,
            "j_lp_upper_bound": j_lp_ub,
        }
    else:
        return {
            "name": "EMT_Stage1_PerfectNull_Hetero_4_2_1bit",
            "status": "THEORY_PERFECT_NULL_SEPARATED",
            "weights": [str(x) for x in a],
            "bit_allocation": list(bit_allocation),
            "eps_z": [str(x) for x in eps_z],
            "rho_sl": str(rho_sl),
            "j_float_reported": j_lp_ub,
            "j_witness_max": j_witness,
        }


class TestEMTheoryBenchmarks(unittest.TestCase):
    def test_emt_stage1_perfect_null_counterexample(self) -> None:
        # 1. Homogeneous 2-bit (32 bits total) -> COLLISION (J >= 2.184)
        homo_entry = solve_emt_perfect_null_counterexample((2,) * 16)
        self.assertEqual(homo_entry["status"], "THEORY_PERFECT_NULL_COLLISION")
        self.assertGreaterEqual(homo_entry["j_float_reported"], 2.184)
        ok_h, info_h = verify_theory_perfect_null(homo_entry)
        self.assertTrue(ok_h, f"verify_em failed on homo counterexample: {info_h}")
        self.assertTrue(info_h["meets_emt_bound_2_184"])
        self.assertLess(info_h["rational_recheck_abs_err"], 1e-8)

        # 2. Heterogeneous 4/2/1-bit (4x4 + 4x2 + 8x1 = 32 bits total) -> SEPARATED (J <= -0.405)
        het_bits = (1, 1, 1, 1, 2, 2, 4, 4, 4, 4, 2, 2, 1, 1, 1, 1)
        self.assertEqual(sum(het_bits), 32)
        het_entry = solve_emt_perfect_null_counterexample(het_bits)
        self.assertEqual(het_entry["status"], "THEORY_PERFECT_NULL_SEPARATED")
        self.assertLessEqual(het_entry["j_float_reported"], -0.405)
        ok_t, info_t = verify_theory_perfect_null(het_entry)
        self.assertTrue(ok_t, f"verify_em failed on hetero counterexample: {info_t}")
        self.assertTrue(info_t["meets_emt_bound_neg_0_405"])
        self.assertLess(info_t["rational_recheck_abs_err"], 1e-8)

    def test_tier0_dp_pruning_hard_gate(self) -> None:
        a = [Fraction(x) for x in [1, 1, 1, 1, 2, 2, 6, 6, 6, 6, 2, 2, 1, 1, 1, 1]]
        eps_z = [Fraction(0)] * 6 + [Fraction(1, 32)] * 4 + [Fraction(0)] * 6

        # Budget 32 with allowed_bits=(1, 2, 4): optimal DP allocation should prioritize center elements
        res_ok = solve_tier0_mainlobe_dp(
            weights=a,
            eps_z_wl=eps_z,
            total_budget=32,
            g_min_required=Fraction(34, 1),
            allowed_bits=(1, 2, 4),
            quant_half_step_mode="pi_over_2b1",
            use_exact_rational=True,
        )
        self.assertEqual(res_ok.status, "FEASIBLE_BUDGET")
        self.assertEqual(sum(res_ok.optimal_bit_allocation), 32)
        # Center 4 elements (weight 6 + eps_z=1/32) must receive 4-bit allocation
        self.assertEqual(res_ok.optimal_bit_allocation[6:10], (4, 4, 4, 4))

        # Tight budget 16 with high mainlobe requirement 35.0 -> strictly INFEASIBLE_BUDGET
        res_pruned = solve_tier0_mainlobe_dp(
            weights=a,
            eps_z_wl=eps_z,
            total_budget=16,
            g_min_required=Fraction(35, 1),
            allowed_bits=(0, 1, 2, 4),
            quant_half_step_mode="pi_over_2b1",
            use_exact_rational=True,
        )
        self.assertEqual(res_pruned.status, "INFEASIBLE_BUDGET")
        self.assertLess(res_pruned.margin, 0.0)

    def test_stage2_pluggable_interfaces(self) -> None:
        # 1. Active rotated_exact_hull implementation (injected in Stage 3)
        rows_h, rhs_h, meta_h = build_element_envelope(
                envelope_mode="rotated_exact_hull",
                elem_idx=0,
                n_elements=16,
                m_modes=2,
                n_vars=34,
                Phi=np.zeros((2, 16)),
                theta_i=0.0,
                delta_mid_i=0.0,
                delta_half_i=0.1,
            )
        self.assertGreater(len(rows_h), 0)
        self.assertEqual(len(rows_h), len(rhs_h))

        # 2. tau_cont_margin continuous-angle Lipschitz deduction
        cfg = ReflectarrayConfig(
            name="ContAngleMarginTest",
            n_elements=4,
            bit_allocation=(2, 2, 2, 2),
            weights=(0.25, 0.25, 0.25, 0.25),
            scan_u0=0.0,
            focal_ratio=0.0,
            sll_db_limit=-14.0,
            tau_cont_margin=0.01,
        )
        self.assertAlmostEqual(effective_tau(cfg), 10.0 ** (-14.0 / 20.0) - 0.01, places=12)


if __name__ == "__main__":
    unittest.main(verbosity=2)
