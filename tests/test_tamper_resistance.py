"""
Standalone Negative Tamper-Resistance Audit Suite for verify_em.py (tests/test_tamper_resistance.py).

Injects 6 adversarial tampering attacks against a genuine PASS Patch-P0 Joint SLL certificate
from outputs_final_paper/certificates_stage9_lite.json and asserts 6/6 (100%) strict REJECT.
"""

from __future__ import annotations

import copy
import json
import sys
import unittest
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List

REPO_ROOT = Path(__file__).resolve().parent.parent
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import verify_em


def run_six_tamper_attacks(log_path: Path | None = None) -> List[Dict[str, Any]]:
    cert_path = REPO_ROOT / "outputs_final_paper" / "certificates_stage9_lite.json"
    data = json.loads(cert_path.read_text(encoding="utf-8"))
    base_cert = copy.deepcopy(data["certificates"][0])

    expected_spec = {
        "gamma_therm": base_cert["config"]["gamma_therm"],
        "rho_lo": base_cert["config"]["rho_lo"],
        "rho_hi": base_cert["config"]["rho_hi"],
        "sidelobe_uv": [(ac["u"], ac["v"]) for ac in base_cert["angle_certificates"]],
    }

    ok_base, info_base = verify_em.verify_joint_sll_certificate(base_cert, expected_spec=expected_spec)
    assert ok_base, f"Sanity check failed: genuine certificate did not pass: {info_base}"

    results: List[Dict[str, Any]] = []

    # 1. Break zero-sum consensus dual sum_g nu_g != 0
    t1 = copy.deepcopy(base_cert)
    mutated = False
    for ac in t1["angle_certificates"]:
        for dc in ac["directions"]:
            if dc["mode"] == "decomposed_lp":
                orig = Fraction(dc["nu_zero_sum"][0][0])
                dc["nu_zero_sum"][0][0] = str(orig + Fraction(1, 10**6))
                mutated = True
                break
        if mutated:
            break
    assert mutated
    ok1, info1 = verify_em.verify_joint_sll_certificate(t1, expected_spec=expected_spec)
    results.append({"test_id": "Tamper Test 1", "attack": "Break zero-sum nu_g", "rejected": not ok1, "detail": info1.get("error", str(info1))})

    # 2. Invert outward rounding / boundary-tight false-safe certificate
    t2 = copy.deepcopy(base_cert)
    t2["rho_sl"] = str(Fraction(t2["rho_sl"]) - Fraction(1, 500))
    t2["rho_eff"] = str(Fraction(t2["rho_eff"]) - Fraction(1, 500))
    ok2, info2 = verify_em.verify_joint_sll_certificate(t2, expected_spec=expected_spec)
    results.append({"test_id": "Tamper Test 2", "attack": "Invert outward rounding", "rejected": not ok2, "detail": info2.get("error", str(info2))})

    # 3. Delete 1 angular grid cell
    t3 = copy.deepcopy(base_cert)
    t3["angle_certificates"].pop()
    ok3, info3 = verify_em.verify_joint_sll_certificate(t3, expected_spec=expected_spec)
    results.append({"test_id": "Tamper Test 3", "attack": "Omit 1 angular grid cell", "rejected": not ok3, "detail": info3.get("error", str(info3))})

    # 4. Shrink ellipsoid radius gamma_therm
    t4 = copy.deepcopy(base_cert)
    t4["config"]["gamma_therm"] = "1/2"
    ok4, info4 = verify_em.verify_joint_sll_certificate(t4, expected_spec=expected_spec)
    results.append({"test_id": "Tamper Test 4", "attack": "Shrink gamma_therm", "rejected": not ok4, "detail": info4.get("error", str(info4))})

    # 5. Remove polygon inscribed-circle contraction cos(pi/K)
    t5 = copy.deepcopy(base_cert)
    t5["rho_eff"] = t5["rho_sl"]
    ok5, info5 = verify_em.verify_joint_sll_certificate(t5, expected_spec=expected_spec)
    results.append({"test_id": "Tamper Test 5", "attack": "Remove cos(pi/K)", "rejected": not ok5, "detail": info5.get("error", str(info5))})

    # 6. Tamper lossy amplitude lower bound rho_lo > rho_hi
    t6 = copy.deepcopy(base_cert)
    t6["config"]["rho_lo"] = "99/100"
    ok6, info6 = verify_em.verify_joint_sll_certificate(t6, expected_spec=expected_spec)
    results.append({"test_id": "Tamper Test 6", "attack": "Tamper rho_lo out of bounds", "rejected": not ok6, "detail": info6.get("error", str(info6))})

    if log_path is not None:
        lines = [
            "========================================================================",
            "EM-A NEGATIVE TAMPER-RESISTANCE AUDIT LOG (release_repo_63)",
            "========================================================================",
            f"Untampered baseline: PASS (exact_j_joint_upper={info_base['exact_j_joint_upper']:.6f})",
            "",
        ]
        for r in results:
            lines.append(f"[{r['test_id']}] {'REJECT' if r['rejected'] else 'FALSE_ACCEPT'} | {r['attack']}")
            lines.append(f"    verifier_response: {r['detail']}")
        n_rej = sum(1 for r in results if r["rejected"])
        lines.append(f"\nSUMMARY: {n_rej}/{len(results)} TAMPERED CERTIFICATES REJECTED")
        log_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    return results


class TestTamperResistance(unittest.TestCase):
    def test_all_six_tamper_attacks_rejected(self) -> None:
        res = run_six_tamper_attacks(REPO_ROOT / "outputs_final_paper" / "tamper_audit.log")
        self.assertEqual(len(res), 6)
        for r in res:
            self.assertTrue(r["rejected"], f"{r['test_id']} was NOT rejected: {r}")


if __name__ == "__main__":
    unittest.main(verbosity=2)
