"""
Independent exact rational verifier (verify_em.py) for EM-A reflectarray certificates.

Dependencies: PURE PYTHON STANDARD LIBRARY ONLY (fractions, json, math, hashlib, pathlib, sys, time).
Zero floating-point tolerances are used to accept certificates:
  - SEPARATED certificates must satisfy exact Fraction inequality U_exact <= tau * cos_lo(pi / K)
    and exact rational volume coverage of the root deformation box for every sidelobe angle.
  - COLLISION witnesses must satisfy exact Fraction inequality |AF_lo(u*, d*)|^2 > tau^2
    on the original nonlinear discrete-quantized complex array factor formula.
  - DDCT_SEPARATED certificates must satisfy exact Fraction inequality at every polytope vertex
    using a valid macro-box relaxation and exact rational coverage of the parameter polytope.
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

# Exact rational enclosure of pi to 31 decimal digits:
# pi = 3.141592653589793238462643383279502884197...
PI_LO = Fraction(31415926535897932384626433832795, 10**31)
PI_HI = Fraction(31415926535897932384626433832796, 10**31)
TWO_PI_LO = 2 * PI_LO
TWO_PI_HI = 2 * PI_HI
HALF_PI_LO = PI_LO / 2
HALF_PI_HI = PI_HI / 2

# Precomputed factorials for alternating Taylor series on [-pi/4, pi/4]
_FACT = [1]
for _i in range(1, 25):
    _FACT.append(_FACT[-1] * _i)

# Rational trig interval caches keyed by compact rational endpoints / (u_key, elem_idx)
_COS_SIN_POINT_CACHE: Dict[Fraction, Tuple[Tuple[Fraction, Fraction], Tuple[Fraction, Fraction]]] = {}
_COS_SIN_IV_CACHE: Dict[Tuple[Fraction, Fraction], Tuple[Tuple[Fraction, Fraction], Tuple[Fraction, Fraction]]] = {}


def clear_trig_caches() -> None:
    _COS_SIN_POINT_CACHE.clear()
    _COS_SIN_IV_CACHE.clear()


def _frac(x: Any) -> Fraction:
    """Parse rational string, int, or float into exact Fraction."""
    if isinstance(x, Fraction):
        return x
    if isinstance(x, str):
        return Fraction(x)
    if isinstance(x, int):
        return Fraction(x)
    # Exact binary float -> Fraction (no rounding error!)
    return Fraction(float(x))


def interval_add(a: Tuple[Fraction, Fraction], b: Tuple[Fraction, Fraction]) -> Tuple[Fraction, Fraction]:
    return (a[0] + b[0], a[1] + b[1])


def interval_sub(a: Tuple[Fraction, Fraction], b: Tuple[Fraction, Fraction]) -> Tuple[Fraction, Fraction]:
    return (a[0] - b[1], a[1] - b[0])


def interval_mul(a: Tuple[Fraction, Fraction], b: Tuple[Fraction, Fraction]) -> Tuple[Fraction, Fraction]:
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(p), max(p))


def interval_scale(c: Fraction, a: Tuple[Fraction, Fraction]) -> Tuple[Fraction, Fraction]:
    if c >= 0:
        return (c * a[0], c * a[1])
    return (c * a[1], c * a[0])


def rational_sqrt_interval(a: Fraction, bits: int = 80) -> Tuple[Fraction, Fraction]:
    """
    Provably sound rational interval [lo, hi] containing sqrt(a) for a >= 0,
    verified by exact Fraction checks lo^2 <= a <= hi^2.
    """
    if a < 0:
        raise ValueError("sqrt of negative number")
    if a == 0:
        return (Fraction(0), Fraction(0))
    # Initial guess via integer sqrt of scaled numerator/denominator
    scale = 1 << (2 * bits)
    num = (a.numerator * scale) // a.denominator
    root = math.isqrt(num)
    lo = Fraction(root, 1 << bits)
    hi = Fraction(root + 1, 1 << bits)
    # Soundness assertion
    assert lo * lo <= a <= hi * hi, "sqrt enclosure failed soundness check"
    return (lo, hi)


_FP_BITS = 56
_FP_SCALE = 1 << _FP_BITS


def _cos_sin_small_point(t: Fraction, n_terms: int = 7) -> Tuple[Tuple[Fraction, Fraction], Tuple[Fraction, Fraction]]:
    """
    Exact alternating-series enclosure of (cos(t), sin(t)) for |t| <= pi/4 + 1e-6 < 1,
    executed in fast fixed-point arbitrary-precision Python `int` (zero Fraction gcd overhead)
    with provably sound outward rounding (+/- 1 ULP per term).
    """
    # Convert t to exact fixed-point integer interval [t_lo, t_hi] / S
    num_s = t.numerator << _FP_BITS
    den = t.denominator
    t_lo = num_s // den
    t_hi = t_lo if (num_s % den == 0) else (t_lo + 1)
    t_mid = t_lo
    # Error from replacing t by t_mid/S is at most 1/S; propagated via Lipschitz <= 1
    lip_pad = 1

    # Work with |t_mid| >= 0 for strictly alternating decreasing terms
    neg = t_mid < 0
    ta = -t_mid if neg else t_mid
    # t2_lo <= (ta/S)^2 * S <= t2_hi
    ta2_raw = ta * ta
    t2_lo = ta2_raw >> _FP_BITS
    t2_hi = t2_lo + (1 if (ta2_raw & (_FP_SCALE - 1)) else 0)

    # Cosine: 1 - t^2/2! + t^4/4! - ...
    # Track exact outer bounds [pow_lo, pow_hi] on (ta/S)^{2k} * S
    c_prev_lo = 0
    c_prev_hi = 0
    c_curr_lo = _FP_SCALE
    c_curr_hi = _FP_SCALE
    pow_lo = _FP_SCALE
    pow_hi = _FP_SCALE
    for k in range(1, n_terms + 1):
        c_prev_lo, c_prev_hi = c_curr_lo, c_curr_hi
        pow_lo = (pow_lo * t2_lo) >> _FP_BITS
        pow_hi = ((pow_hi * t2_hi) >> _FP_BITS) + 1
        f2k = _FACT[2 * k]
        term_lo = pow_lo // f2k
        term_hi = (pow_hi // f2k) + 1
        if k % 2 == 1:
            c_curr_lo -= term_hi
            c_curr_hi -= term_lo
        else:
            c_curr_lo += term_lo
            c_curr_hi += term_hi
    c_lo = min(c_prev_lo, c_curr_lo) - lip_pad
    c_hi = max(c_prev_hi, c_curr_hi) + lip_pad

    # Sine: t - t^3/3! + t^5/5! - ...
    s_prev_lo = 0
    s_prev_hi = 0
    s_curr_lo = ta
    s_curr_hi = ta
    pow_lo = ta
    pow_hi = ta
    for k in range(1, n_terms + 1):
        s_prev_lo, s_prev_hi = s_curr_lo, s_curr_hi
        pow_lo = (pow_lo * t2_lo) >> _FP_BITS
        pow_hi = ((pow_hi * t2_hi) >> _FP_BITS) + 1
        f2k1 = _FACT[2 * k + 1]
        term_lo = pow_lo // f2k1
        term_hi = (pow_hi // f2k1) + 1
        if k % 2 == 1:
            s_curr_lo -= term_hi
            s_curr_hi -= term_lo
        else:
            s_curr_lo += term_lo
            s_curr_hi += term_hi
    s_lo = min(s_prev_lo, s_curr_lo) - lip_pad
    s_hi = max(s_prev_hi, s_curr_hi) + lip_pad
    if neg:
        s_lo, s_hi = -s_hi, -s_lo

    return (
        (Fraction(c_lo, _FP_SCALE), Fraction(c_hi, _FP_SCALE)),
        (Fraction(s_lo, _FP_SCALE), Fraction(s_hi, _FP_SCALE)),
    )


def cos_sin_interval(x_iv: Tuple[Fraction, Fraction]) -> Tuple[Tuple[Fraction, Fraction], Tuple[Fraction, Fraction]]:
    """
    Provably sound rational interval enclosure of (cos(x), sin(x)) for any x in [x_lo, x_hi].
    Uses exact quadrant reduction into [-pi/4, pi/4] + compact rational midpoint rounding
    (with exact Lipschitz propagation |cos'|, |sin'| <= 1) + dictionary caching.
    """
    cached = _COS_SIN_IV_CACHE.get(x_iv)
    if cached is not None:
        return cached

    x_lo, x_hi = x_iv
    x_mid = (x_lo + x_hi) / 2
    half_w = (x_hi - x_lo) / 2

    # Reduce x_mid to k * (pi/2) + r where r in [-pi/4, pi/4]
    k = round(float(x_mid) / (math.pi / 2.0))
    if k >= 0:
        r_lo = x_mid - k * HALF_PI_HI
        r_hi = x_mid - k * HALF_PI_LO
    else:
        r_lo = x_mid - k * HALF_PI_LO
        r_hi = x_mid - k * HALF_PI_HI

    r_mid = (r_lo + r_hi) / 2
    # Compact r_mid to <= 16-digit denominator and absorb rounding error soundly into r_err
    r_compact = r_mid.limit_denominator(10**16)
    r_err = (r_hi - r_lo) / 2 + half_w + abs(r_mid - r_compact)

    if abs(r_compact) >= Fraction(9, 10):
        raise ValueError(f"Quadrant reduction failed: |r_compact|={float(r_compact)}")

    pt_cached = _COS_SIN_POINT_CACHE.get(r_compact)
    if pt_cached is None:
        pt_cached = _cos_sin_small_point(r_compact, n_terms=6)
        if len(_COS_SIN_POINT_CACHE) < 200000:
            _COS_SIN_POINT_CACHE[r_compact] = pt_cached
    c_r, s_r = pt_cached

    c_r = (max(Fraction(-1), c_r[0] - r_err), min(Fraction(1), c_r[1] + r_err))
    s_r = (max(Fraction(-1), s_r[0] - r_err), min(Fraction(1), s_r[1] + r_err))

    q = k % 4
    if q == 0:
        res = (c_r, s_r)
    elif q == 1:
        res = ((-s_r[1], -s_r[0]), c_r)
    elif q == 2:
        res = ((-c_r[1], -c_r[0]), (-s_r[1], -s_r[0]))
    else:
        res = (s_r, (-c_r[1], -c_r[0]))

    if len(_COS_SIN_IV_CACHE) < 200000:
        _COS_SIN_IV_CACHE[x_iv] = res
    return res


def _iv_mid_rad(iv: Tuple[Fraction, Fraction], max_denom: int = 10**18) -> Tuple[Fraction, Fraction]:
    """
    Return a compact rational midpoint m and exact radius rad >= 0 such that
    iv is contained in [m - rad, m + rad]. Keeps Fraction denominators small and fast.
    """
    lo, hi = iv
    mid = ((lo + hi) / 2).limit_denominator(max_denom)
    rad = max(mid - lo, hi - mid)
    return mid, rad


def compute_nominal_phase_intervals(cfg_dict: Dict[str, Any], u_q: Fraction) -> List[Tuple[Fraction, Fraction]]:
    """
    Compute exact rational interval enclosures of theta_n(u) = 2*pi*x_n*u + phi_feed_n + psi_n
    for each element n = 0..N-1.
    """
    n = int(cfg_dict["n_elements"])
    spacing = _frac(cfg_dict["element_spacing_wl"])
    focal_ratio = _frac(cfg_dict["focal_ratio"])
    bits = [int(b) for b in cfg_dict["bit_allocation"]]
    phase_idx = [int(i) for i in cfg_dict["phase_indices"]]

    aperture = n * spacing
    focal_len = focal_ratio * aperture

    theta_ivs: List[Tuple[Fraction, Fraction]] = []
    for i in range(n):
        x_i = (Fraction(i) - Fraction(n - 1, 2)) * spacing
        # 2 * pi * x_i * u
        steer_iv = interval_scale(x_i * u_q, (TWO_PI_LO, TWO_PI_HI))

        # Feed phase: -2 * pi * (sqrt(F^2 + x_i^2) - F)
        if focal_ratio > 0:
            r_iv = rational_sqrt_interval(focal_len * focal_len + x_i * x_i)
            diff_iv = (r_iv[0] - focal_len, r_iv[1] - focal_len)
            feed_iv = interval_mul((-TWO_PI_HI, -TWO_PI_LO), diff_iv)
        else:
            feed_iv = (Fraction(0), Fraction(0))

        # Quantized phase: idx * 2 * pi / 2^{b_i}
        levels = 1 << bits[i]
        psi_scale = Fraction(phase_idx[i] % levels, levels)
        psi_iv = interval_scale(psi_scale, (TWO_PI_LO, TWO_PI_HI))

        theta_ivs.append(interval_add(interval_add(steer_iv, feed_iv), psi_iv))
    return theta_ivs


def verify_collision_witness(cfg_dict: Dict[str, Any], witness: Dict[str, Any]) -> Tuple[bool, Dict[str, Any]]:
    """
    Independently verify a COLLISION witness on the original nonlinear discrete-quantized
    complex array factor formula using exact Fraction interval arithmetic.
    Strictly requires:
      1. d* lies inside mode_bounds.
      2. mag2_lo > tau^2 (exact Fraction comparison, ZERO tolerance).
    """
    u_q = _frac(witness["u"])
    d_q = [_frac(v) for v in witness["d"]]
    tau_q = _frac(cfg_dict["tau"])
    weights_q = [_frac(w) for w in cfg_dict["weights"]]
    modes_q = [[_frac(v) for v in mode] for mode in cfg_dict["deformation_modes"]]
    bounds_q = [(_frac(lo), _frac(hi)) for lo, hi in cfg_dict["mode_bounds"]]

    # 1. Check d* in box
    for m, (dm, (lo, hi)) in enumerate(zip(d_q, bounds_q)):
        if not (lo <= dm <= hi):
            return False, {"error": f"Witness d[{m}] out of bounds"}

    # 2. Evaluate exact interval enclosure of AF(u*, d*)
    theta_ivs = compute_nominal_phase_intervals(cfg_dict, u_q)
    n = int(cfg_dict["n_elements"])
    re_iv = (Fraction(0), Fraction(0))
    im_iv = (Fraction(0), Fraction(0))

    for i in range(n):
        delta_i = sum((modes_q[m][i] * d_q[m] for m in range(len(d_q))), Fraction(0))
        phi_iv = (theta_ivs[i][0] + delta_i, theta_ivs[i][1] + delta_i)
        c_iv, s_iv = cos_sin_interval(phi_iv)
        re_iv = interval_add(re_iv, interval_scale(weights_q[i], c_iv))
        im_iv = interval_add(im_iv, interval_scale(weights_q[i], s_iv))

    # Exact lower bound on Re^2 + Im^2
    re_min_abs = Fraction(0) if (re_iv[0] <= 0 <= re_iv[1]) else min(abs(re_iv[0]), abs(re_iv[1]))
    im_min_abs = Fraction(0) if (im_iv[0] <= 0 <= im_iv[1]) else min(abs(im_iv[0]), abs(im_iv[1]))
    re_max_abs = max(abs(re_iv[0]), abs(re_iv[1]))
    im_max_abs = max(abs(im_iv[0]), abs(im_iv[1]))

    mag2_lo = re_min_abs * re_min_abs + im_min_abs * im_min_abs
    mag2_hi = re_max_abs * re_max_abs + im_max_abs * im_max_abs
    tau2 = tau_q * tau_q

    passed = mag2_lo > tau2
    mag_lo_f = math.sqrt(float(mag2_lo))
    mag_hi_f = math.sqrt(float(mag2_hi))
    float_mag = float(witness["af_mag"])
    recheck_err = abs(float_mag - 0.5 * (mag_lo_f + mag_hi_f))

    return passed, {
        "passed": passed,
        "u": float(u_q),
        "d": [float(v) for v in d_q],
        "af_mag_exact_lo": mag_lo_f,
        "af_mag_exact_hi": mag_hi_f,
        "tau": float(tau_q),
        "j_exact_lo": mag_lo_f - float(tau_q),
        "j_float_reported": float(witness["margin_j"]),
        "nonlinear_recheck_abs_err": recheck_err,
    }


def _verify_box_partition(
    root_box: Sequence[Tuple[Fraction, Fraction]],
    sub_boxes: Sequence[Sequence[Tuple[Fraction, Fraction]]],
) -> Tuple[bool, str]:
    """
    Verify exact rational partition of root_box by sub_boxes:
      1. Every sub-box is contained in root_box and has positive volume.
      2. Pairwise interior-disjoint.
      3. Exact rational sum of volumes equals root_box volume.
    """
    m = len(root_box)
    if m == 0:
        return (len(sub_boxes) == 1), "0D box check"

    def box_vol(b: Sequence[Tuple[Fraction, Fraction]]) -> Fraction:
        v = Fraction(1)
        for lo, hi in b:
            if hi <= lo:
                return Fraction(0)
            v *= hi - lo
        return v

    root_vol = box_vol(root_box)
    total_vol = Fraction(0)
    for idx, sb in enumerate(sub_boxes):
        for j in range(m):
            if sb[j][0] < root_box[j][0] or sb[j][1] > root_box[j][1] or sb[j][0] >= sb[j][1]:
                return False, f"Sub-box {idx} out of root bounds on dim {j}"
        total_vol += box_vol(sb)

    # Check pairwise interior disjointness
    n_sb = len(sub_boxes)
    for i in range(n_sb):
        for j in range(i + 1, n_sb):
            overlap = True
            for d in range(m):
                if sub_boxes[i][d][1] <= sub_boxes[j][d][0] or sub_boxes[j][d][1] <= sub_boxes[i][d][0]:
                    overlap = False
                    break
            if overlap:
                return False, f"Sub-boxes {i} and {j} have overlapping interiors"

    if total_vol != root_vol:
        return False, f"Volume mismatch: sum={float(total_vol)} != root={float(root_vol)}"
    return True, "Exact rational partition verified"


def _cos_interval_max_exact(psi_lo: Fraction, psi_hi: Fraction) -> Fraction:
    """
    Provably sound exact Fraction upper bound on max_{t in [psi_lo, psi_hi]} cos(t).
    Returns 1 if [psi_lo, psi_hi] could contain any multiple 2*pi*m;
    otherwise returns max(cos_hi(psi_lo), cos_hi(psi_hi)).
    """
    if psi_hi - psi_lo >= TWO_PI_LO:
        return Fraction(1)
    m_lo = math.floor(float(psi_lo) / (2.0 * math.pi)) - 1
    m_hi = math.ceil(float(psi_hi) / (2.0 * math.pi)) + 1
    for m in range(m_lo, m_hi + 1):
        # Interval for 2*pi*m
        if m >= 0:
            pk_lo, pk_hi = m * TWO_PI_LO, m * TWO_PI_HI
        else:
            pk_lo, pk_hi = m * TWO_PI_HI, m * TWO_PI_LO
        if pk_hi >= psi_lo and pk_lo <= psi_hi:
            return Fraction(1)
    c_lo, _ = cos_sin_interval((psi_lo, psi_lo))
    c_hi, _ = cos_sin_interval((psi_hi, psi_hi))
    return max(c_lo[1], c_hi[1])


def _build_rational_relaxation_and_bound(
    cfg_dict: Dict[str, Any],
    u_q: Fraction,
    box_q: Sequence[Tuple[Fraction, Fraction]],
    k_gon: int,
    duals_k: Sequence[Any],
    cos_a_mid: Sequence[Fraction],
    sin_a_mid: Sequence[Fraction],
    obj_err: Fraction,
) -> Tuple[Fraction, Fraction, int]:
    """
    Build exact outward-rounded rational relaxation A_Q x <= b_Q for (u_q, box_q)
    and evaluate the Neumaier-Shcherbina exact rational dual upper bound for all K faces.
    If duals_k[k] is None, verifies direction k via exact Fraction interval pre-screening.
    Returns (max_u_exact_over_k, max_dual_residual_term, interval_verified_dirs).
    """
    n = int(cfg_dict["n_elements"])
    weights_q = [_frac(w) for w in cfg_dict["weights"]]
    modes_q = [[_frac(v) for v in mode] for mode in cfg_dict["deformation_modes"]]
    m_modes = len(modes_q)
    n_vars = m_modes + 2 * n

    lb = [box_q[m][0] for m in range(m_modes)] + [Fraction(-1)] * (2 * n)
    ub = [box_q[m][1] for m in range(m_modes)] + [Fraction(1)] * (2 * n)

    # Exact element-wise deformation intervals
    delta_lo = [Fraction(0)] * n
    delta_hi = [Fraction(0)] * n
    for m in range(m_modes):
        d_l, d_h = box_q[m]
        for i in range(n):
            p = modes_q[m][i]
            delta_lo[i] += min(p * d_l, p * d_h)
            delta_hi[i] += max(p * d_l, p * d_h)

    delta_mid = [(delta_lo[i] + delta_hi[i]) / 2 for i in range(n)]
    delta_half = [(delta_hi[i] - delta_lo[i]) / 2 for i in range(n)]
    theta_ivs = compute_nominal_phase_intervals(cfg_dict, u_q)

    # Only build LP rows if at least one direction uses LP duals
    need_lp_rows = any(lam_raw is not None for lam_raw in duals_k)
    rows: List[Tuple[List[Tuple[int, Fraction]], Fraction]] = []
    if need_lp_rows:
        for m in range(m_modes):
            rows.append(([(m, Fraction(1))], box_q[m][1]))
            rows.append(([(m, Fraction(-1))], -box_q[m][0]))

        for i in range(n):
            c_idx = m_modes + i
            s_idx = m_modes + n + i
            h = delta_half[i]
            phi_mid_iv = (theta_ivs[i][0] + delta_mid[i], theta_ivs[i][1] + delta_mid[i])
            cm_iv, sm_iv = cos_sin_interval(phi_mid_iv)
            cm, cm_rad = _iv_mid_rad(cm_iv)
            sm, sm_rad = _iv_mid_rad(sm_iv)

            rem = (h * h) / 2
            pad_c = cm_rad + sm_rad * h
            pad_s = sm_rad + cm_rad * h

            r1 = [(c_idx, Fraction(1))] + [(m, sm * modes_q[m][i]) for m in range(m_modes) if modes_q[m][i] != 0]
            rows.append((r1, cm + sm * delta_mid[i] + rem + pad_c))
            r2 = [(col, -val) for col, val in r1]
            rows.append((r2, -cm - sm * delta_mid[i] + rem + pad_c))

            r3 = [(s_idx, Fraction(1))] + [(m, -cm * modes_q[m][i]) for m in range(m_modes) if modes_q[m][i] != 0]
            rows.append((r3, sm - cm * delta_mid[i] + rem + pad_s))
            r4 = [(col, -val) for col, val in r3]
            rows.append((r4, -sm + cm * delta_mid[i] + rem + pad_s))

            if h <= HALF_PI_LO - Fraction(1, 10**9):
                ch_iv, _ = cos_sin_interval((h, h))
                rows.append(([(c_idx, -cm), (s_idx, -sm)], -ch_iv[0] + cm_rad + sm_rad))

            for shift in (Fraction(0), -h, h):
                pt_iv = (phi_mid_iv[0] + shift, phi_mid_iv[1] + shift)
                ct_iv, st_iv = cos_sin_interval(pt_iv)
                ct, ct_rad = _iv_mid_rad(ct_iv)
                st, st_rad = _iv_mid_rad(st_iv)
                rows.append(([(c_idx, ct), (s_idx, st)], Fraction(1) + ct_rad + st_rad))

    n_rows = len(rows)
    max_u_exact = Fraction(-10**9)
    max_resid = Fraction(0)
    iv_dirs = 0

    for k in range(k_gon):
        lam_raw = duals_k[k]
        if lam_raw is None:
            # Exact rational interval pre-screen verification for direction alpha_k = 2*pi*k/K
            alpha_iv = interval_scale(Fraction(k, k_gon), (TWO_PI_LO, TWO_PI_HI))
            u_iv_exact = Fraction(0)
            for i in range(n):
                psi_lo = theta_ivs[i][0] + delta_lo[i] - alpha_iv[1]
                psi_hi = theta_ivs[i][1] + delta_hi[i] - alpha_iv[0]
                u_iv_exact += weights_q[i] * _cos_interval_max_exact(psi_lo, psi_hi)
            iv_dirs += 1
            if u_iv_exact > max_u_exact:
                max_u_exact = u_iv_exact
            continue

        if len(lam_raw) != n_rows:
            raise ValueError(f"Dual length mismatch: got {len(lam_raw)}, expected {n_rows}")

        lam_q: List[Fraction] = []
        for v in lam_raw:
            fv = _frac(v)
            if fv < 0:
                raise ValueError(f"Negative dual multiplier detected: {v}")
            lam_q.append(fv)

        at_lam = [Fraction(0)] * n_vars
        lam_b = Fraction(0)
        for row_idx, (entries, rhs_val) in enumerate(rows):
            l_val = lam_q[row_idx]
            if l_val == 0:
                continue
            lam_b += l_val * rhs_val
            for col, a_val in entries:
                at_lam[col] += l_val * a_val

        resid_term = Fraction(0)
        for j in range(n_vars):
            if j < m_modes:
                q_j = Fraction(0)
            elif j < m_modes + n:
                q_j = weights_q[j - m_modes] * cos_a_mid[k]
            else:
                q_j = weights_q[j - m_modes - n] * sin_a_mid[k]
            r_j = q_j - at_lam[j]
            resid_term += max(r_j * lb[j], r_j * ub[j])

        u_exact = lam_b + resid_term + obj_err
        if u_exact > max_u_exact:
            max_u_exact = u_exact
        if resid_term > max_resid:
            max_resid = resid_term

    return max_u_exact, max_resid, iv_dirs


def _build_rational_rotated_hull_and_bound(
    cfg_dict: Dict[str, Any],
    u_q: Fraction,
    box_q: Sequence[Tuple[Fraction, Fraction]],
    k_gon: int,
    duals_k: Sequence[Any],
    hull_meta_k: Sequence[Any],
    theta_ivs_precomp: Optional[List[Tuple[Fraction, Fraction]]] = None,
) -> Tuple[Fraction, Fraction, int]:
    """
    Exact pure-Fraction verifier for EM-T Stage 2A rotated 1D exact convex/concave hull certificates.
    Reconstructs every tangent/secant inequality with provably sound outward Fraction rounding
    and computes the exact Neumaier-Shcherbina dual upper bound over all K polygon directions.
    """
    n = int(cfg_dict["n_elements"])
    weights_q = [_frac(w) for w in cfg_dict["weights"]]
    modes_q = [[_frac(v) for v in mode] for mode in cfg_dict["deformation_modes"]]
    m_modes = len(modes_q)
    n_vars = m_modes + n

    lb = [box_q[m][0] for m in range(m_modes)] + [Fraction(-1)] * n
    ub = [box_q[m][1] for m in range(m_modes)] + [Fraction(1)] * n

    delta_lo = [Fraction(0)] * n
    delta_hi = [Fraction(0)] * n
    for m in range(m_modes):
        d_l, d_h = box_q[m]
        for i in range(n):
            p = modes_q[m][i]
            delta_lo[i] += min(p * d_l, p * d_h)
            delta_hi[i] += max(p * d_l, p * d_h)

    theta_ivs = theta_ivs_precomp if theta_ivs_precomp is not None else compute_nominal_phase_intervals(cfg_dict, u_q)
    max_u_exact = Fraction(-10**9)
    max_resid = Fraction(0)
    iv_dirs = 0

    for k in range(k_gon):
        alpha_iv = interval_scale(Fraction(k, k_gon), (TWO_PI_LO, TWO_PI_HI))
        lam_raw = duals_k[k]
        if lam_raw is None:
            # Exact rational interval pre-screen verification
            u_iv_exact = Fraction(0)
            for i in range(n):
                psi_lo = theta_ivs[i][0] + delta_lo[i] - alpha_iv[1]
                psi_hi = theta_ivs[i][1] + delta_hi[i] - alpha_iv[0]
                u_iv_exact += weights_q[i] * _cos_interval_max_exact(psi_lo, psi_hi)
            iv_dirs += 1
            if u_iv_exact > max_u_exact:
                max_u_exact = u_iv_exact
            continue

        meta_elems = hull_meta_k[k]
        if meta_elems is None or len(meta_elems) != n:
            raise ValueError(f"Missing rotated_exact_hull metadata for direction k={k}")

        rows: List[Tuple[List[Tuple[int, Fraction]], Fraction]] = []
        # 1. Explicit box constraints on d_m (2M rows)
        for m in range(m_modes):
            rows.append(([(m, Fraction(1))], box_q[m][1]))
            rows.append(([(m, Fraction(-1))], -box_q[m][0]))

        # 2. Per-element sound outward-rounded rotated hull inequalities
        for i in range(n):
            z_idx = m_modes + i
            pm = int(meta_elems[i]["period_m"])
            psi_base_iv = interval_sub(theta_ivs[i], alpha_iv)
            shift_iv = interval_scale(Fraction(pm), (TWO_PI_LO, TWO_PI_HI))
            # Reduced base interval: phi_base = psi_base - 2*pi*m
            phi_base_iv = interval_sub(psi_base_iv, shift_iv)
            phi_lo = phi_base_iv[0] + delta_lo[i]
            phi_hi = phi_base_iv[1] + delta_hi[i]
            max_abs_phi = max(abs(phi_lo), abs(phi_hi))

            c_lo_iv, _ = cos_sin_interval((phi_lo, phi_lo))
            c_hi_iv, _ = cos_sin_interval((phi_hi, phi_hi))

            for ln in meta_elems[i]["lines"]:
                is_upper = bool(ln["is_upper"])
                kind = str(ln["kind"])

                if kind == "const":
                    if is_upper:
                        # Sound upper bound on [phi_lo, phi_hi]
                        val_u = _cos_interval_max_exact(phi_lo, phi_hi)
                        rows.append(([(z_idx, Fraction(1))], val_u))
                    else:
                        rows.append(([(z_idx, Fraction(-1))], Fraction(1)))
                    continue

                if kind == "tangent":
                    p_q = _frac(ln["p_reduced"])
                    cp_iv, sp_iv = cos_sin_interval((p_q, p_q))
                    k_iv = (-sp_iv[1], -sp_iv[0])
                    b_tilde_iv = interval_add(cp_iv, interval_scale(p_q, sp_iv))
                    k_q, k_rad = _iv_mid_rad(k_iv)
                    b_q, b_rad = _iv_mid_rad(b_tilde_iv)
                    # Outward padding for replacing exact (k, b_tilde) by (k_q, b_q) on [phi_lo, phi_hi]
                    pad = k_rad * max_abs_phi + b_rad

                    # Verify tangent validity across inflection points & absorb any 1-ULP bisection shortfall
                    if is_upper:
                        # Must have p_q in [-pi/2, pi/2] (concave region)
                        if not (-HALF_PI_HI <= p_q <= HALF_PI_HI):
                            raise ValueError(f"Invalid upper tangent point p={float(p_q)} outside [-pi/2, pi/2]")
                        # Check endpoints (covers Cases 1, 3, 4 rigorously)
                        val_at_lo = k_q * phi_lo + b_q + pad
                        val_at_hi = k_q * phi_hi + b_q + pad
                        shortfall = max(Fraction(0), c_lo_iv[1] - val_at_lo, c_hi_iv[1] - val_at_hi)
                        pad += shortfall
                    else:
                        # Lower tangent must lie in convex region (|p_q| >= pi/2)
                        if not (p_q >= HALF_PI_LO or p_q <= -HALF_PI_LO):
                            raise ValueError(f"Invalid lower tangent point p={float(p_q)} inside (-pi/2, pi/2)")
                        val_at_lo = k_q * phi_lo + b_q - pad
                        val_at_hi = k_q * phi_hi + b_q - pad
                        shortfall = max(Fraction(0), val_at_lo - c_lo_iv[0], val_at_hi - c_hi_iv[0])
                        pad += shortfall

                elif kind == "secant":
                    width = phi_hi - phi_lo
                    if width <= 0 or width > PI_HI:
                        raise ValueError(f"Invalid secant width {float(width)}")
                    # Exact secant slope & intercept intervals
                    diff_c_iv = interval_sub(c_hi_iv, c_lo_iv)
                    k_iv = (diff_c_iv[0] / width, diff_c_iv[1] / width)
                    b_tilde_iv = interval_sub(c_lo_iv, interval_scale(phi_lo, k_iv))
                    k_q, k_rad = _iv_mid_rad(k_iv)
                    b_q, b_rad = _iv_mid_rad(b_tilde_iv)
                    pad = k_rad * max_abs_phi + b_rad
                    if is_upper:
                        # Upper secant valid on convex region or Case 3/4 when g_u <= 0
                        # Check endpoints strictly
                        val_at_lo = k_q * phi_lo + b_q + pad
                        val_at_hi = k_q * phi_hi + b_q + pad
                        pad += max(Fraction(0), c_lo_iv[1] - val_at_lo, c_hi_iv[1] - val_at_hi)
                    else:
                        val_at_lo = k_q * phi_lo + b_q - pad
                        val_at_hi = k_q * phi_hi + b_q - pad
                        pad += max(Fraction(0), val_at_lo - c_lo_iv[0], val_at_hi - c_hi_iv[0])
                else:
                    raise ValueError(f"Unknown hull line kind: {kind}")

                # Convert phi = phi_base + sum_m Phi[m, i] d_m into A x <= b with outward rounding on phi_base_iv
                k_phi_base_iv = interval_scale(k_q, phi_base_iv)
                if is_upper:
                    # z_i - k_q * sum_m Phi[m,i] d_m <= k_q * phi_base + b_q + pad
                    rhs_val = k_phi_base_iv[1] + b_q + pad
                    entries = [(z_idx, Fraction(1))] + [
                        (m, -k_q * modes_q[m][i]) for m in range(m_modes) if modes_q[m][i] != 0 and k_q != 0
                    ]
                    rows.append((entries, rhs_val))
                else:
                    # -z_i + k_q * sum_m Phi[m,i] d_m <= -k_q * phi_base - b_q + pad
                    rhs_val = -k_phi_base_iv[0] - b_q + pad
                    entries = [(z_idx, Fraction(-1))] + [
                        (m, k_q * modes_q[m][i]) for m in range(m_modes) if modes_q[m][i] != 0 and k_q != 0
                    ]
                    rows.append((entries, rhs_val))

        n_rows = len(rows)
        if len(lam_raw) != n_rows:
            raise ValueError(f"Rotated hull dual length mismatch at k={k}: got {len(lam_raw)}, expected {n_rows}")

        lam_q: List[Fraction] = []
        for v in lam_raw:
            fv = _frac(v)
            if fv < 0:
                raise ValueError(f"Negative dual multiplier detected: {v}")
            lam_q.append(fv)

        at_lam = [Fraction(0)] * n_vars
        lam_b = Fraction(0)
        for row_idx, (entries, rhs_val) in enumerate(rows):
            l_val = lam_q[row_idx]
            if l_val == 0:
                continue
            lam_b += l_val * rhs_val
            for col, a_val in entries:
                at_lam[col] += l_val * a_val

        resid_term = Fraction(0)
        for j in range(n_vars):
            q_j = Fraction(0) if j < m_modes else weights_q[j - m_modes]
            r_j = q_j - at_lam[j]
            resid_term += max(r_j * lb[j], r_j * ub[j])

        u_exact = lam_b + resid_term
        if u_exact > max_u_exact:
            max_u_exact = u_exact
        if resid_term > max_resid:
            max_resid = resid_term

    return max_u_exact, max_resid, iv_dirs


def _polygon_rational_constants(k_gon: int, sum_weights: Fraction) -> Tuple[List[Fraction], List[Fraction], Fraction, Fraction]:
    """Compute rational midpoints for (cos(2*pi*k/K), sin(2*pi*k/K)), objective error, and cos_lo(pi/K)."""
    cos_mids: List[Fraction] = []
    sin_mids: List[Fraction] = []
    max_rad = Fraction(0)
    for k in range(k_gon):
        ang_iv = interval_scale(Fraction(k, k_gon), (TWO_PI_LO, TWO_PI_HI))
        c_iv, s_iv = cos_sin_interval(ang_iv)
        cm, cr = _iv_mid_rad(c_iv)
        sm, sr = _iv_mid_rad(s_iv)
        cos_mids.append(cm)
        sin_mids.append(sm)
        max_rad = max(max_rad, cr + sr)

    obj_err = sum_weights * max_rad
    half_ang_iv = interval_scale(Fraction(1, k_gon), (PI_LO, PI_HI))
    cos_pi_k_iv, _ = cos_sin_interval(half_ang_iv)
    return cos_mids, sin_mids, obj_err, cos_pi_k_iv[0]


def compute_tau_cont_margin_exact(cfg_dict: Dict[str, Any]) -> Tuple[Fraction, Fraction]:
    """
    Independent exact Fraction calculation of EM-T Stage 2B second-order Peano deduction:
      x_bar = (1/W) * sum_n w_n * x_n
      L1_hi = (TWO_PI_HI / W) * sum_n w_n * |x_n - x_bar|
      L2_hi = (TWO_PI_HI^2 / W) * sum_n w_n * (x_n - x_bar)^2
      delta_tau_hi = min((1/2) * L1_hi * delta_u, (1/8) * L2_hi * delta_u^2)
    Returns (delta_tau_hi, abs_err_vs_reported) where delta_tau_hi is a provably sound UPPER bound
    on the theoretical deduction so tau_eff_exact = tau_discrete - delta_tau_hi is strictly conservative.
    """
    if not cfg_dict.get("continuous_angle_cert", False):
        return Fraction(0), Fraction(0)
    delta_u = _frac(cfg_dict.get("delta_u_step", 0))
    if delta_u <= 0:
        return Fraction(0), Fraction(0)

    n = int(cfg_dict["n_elements"])
    spacing = _frac(cfg_dict["element_spacing_wl"])
    weights_q = [_frac(w) for w in cfg_dict["weights"]]
    W = sum(weights_q, Fraction(0))
    xs = [(Fraction(i) - Fraction(n - 1, 2)) * spacing for i in range(n)]
    x_bar = sum((w * x for w, x in zip(weights_q, xs)), Fraction(0)) / W

    s1 = sum((w * abs(x - x_bar) for w, x in zip(weights_q, xs)), Fraction(0)) / W
    s2 = sum((w * (x - x_bar) * (x - x_bar) for w, x in zip(weights_q, xs)), Fraction(0)) / W

    l1_hi = TWO_PI_HI * s1
    l2_hi = TWO_PI_HI * TWO_PI_HI * s2
    m1_hi = Fraction(1, 2) * l1_hi * delta_u
    m2_hi = Fraction(1, 8) * l2_hi * delta_u * delta_u
    delta_tau_hi = min(m1_hi, m2_hi)

    reported = _frac(cfg_dict.get("tau_cont_margin", 0))
    return delta_tau_hi, abs(delta_tau_hi - reported)


def verify_separated_certificate(entry: Dict[str, Any]) -> Tuple[bool, Dict[str, Any]]:
    """Verify a complete SEPARATED branch-and-bound dual certificate in exact Fraction arithmetic."""
    cfg_dict = entry["config"]
    k_gon = int(entry["k_gon"])
    tau_q = _frac(cfg_dict["tau"])
    cont_margin_hi, cont_margin_err = compute_tau_cont_margin_exact(cfg_dict)
    if cfg_dict.get("continuous_angle_cert", False) and "tau_discrete" in cfg_dict:
        tau_disc_q = _frac(cfg_dict["tau_discrete"])
        tau_eff_conservative = tau_disc_q - cont_margin_hi
        # Use strictly conservative minimum of reported tau and exact Peano-deducted tau
        tau_q = min(tau_q, tau_eff_conservative)

    weights_q = [_frac(w) for w in cfg_dict["weights"]]
    root_box = [(_frac(lo), _frac(hi)) for lo, hi in cfg_dict["mode_bounds"]]
    angles_q = [_frac(u) for u in cfg_dict["sidelobe_angles_u"]]

    cos_mids, sin_mids, obj_err, cos_pi_k_lo = _polygon_rational_constants(k_gon, sum(weights_q, Fraction(0)))
    tau_poly_exact = tau_q * cos_pi_k_lo

    # Group branch certificates by angle u
    by_angle: Dict[Fraction, List[Dict[str, Any]]] = {u: [] for u in angles_q}
    for bc in entry["branch_certificates"]:
        u_q = _frac(bc["u"])
        matched = None
        for ua in angles_q:
            if abs(ua - u_q) == 0 or abs(float(ua - u_q)) < 1e-12:
                matched = ua
                break
        if matched is None:
            return False, {"error": f"Certificate angle {bc['u']} not in config"}
        by_angle[matched].append(bc)

    verified_branches = 0
    total_iv_dirs = 0
    global_max_u = Fraction(-10**9)
    global_max_resid = Fraction(0)

    # Precompute and cache nominal phase intervals per (u_idx, elem_idx)
    theta_cache: Dict[Fraction, List[Tuple[Fraction, Fraction]]] = {}

    for ua in angles_q:
        bcs = by_angle[ua]
        sub_boxes = [[(_frac(lo), _frac(hi)) for lo, hi in bc["box"]] for bc in bcs]
        ok_part, part_msg = _verify_box_partition(root_box, sub_boxes)
        if not ok_part:
            return False, {"error": f"Angle u={float(ua)} partition failed: {part_msg}"}

        if ua not in theta_cache:
            theta_cache[ua] = compute_nominal_phase_intervals(cfg_dict, ua)
        theta_ivs_ua = theta_cache[ua]

        for bc, box_q in zip(bcs, sub_boxes):
            env_mode = bc.get("envelope_mode", "taylor1")
            if env_mode == "rotated_exact_hull":
                u_exact, max_res, iv_dirs = _build_rational_rotated_hull_and_bound(
                    cfg_dict=cfg_dict,
                    u_q=ua,
                    box_q=box_q,
                    k_gon=k_gon,
                    duals_k=bc["duals"],
                    hull_meta_k=bc["hull_meta"],
                    theta_ivs_precomp=theta_ivs_ua,
                )
            else:
                u_exact, max_res, iv_dirs = _build_rational_relaxation_and_bound(
                    cfg_dict=cfg_dict,
                    u_q=ua,
                    box_q=box_q,
                    k_gon=k_gon,
                    duals_k=bc["duals"],
                    cos_a_mid=cos_mids,
                    sin_a_mid=sin_mids,
                    obj_err=obj_err,
                )
            if u_exact > tau_poly_exact:
                return False, {
                    "error": (
                        f"Branch bound FAILED at u={float(ua)}: "
                        f"U_exact={float(u_exact):.12f} > tau_poly={float(tau_poly_exact):.12f}"
                    )
                }
            verified_branches += 1
            total_iv_dirs += iv_dirs
            if u_exact > global_max_u:
                global_max_u = u_exact
            if max_res > global_max_resid:
                global_max_resid = max_res

    out_info: Dict[str, Any] = {
        "passed": True,
        "verified_branches": verified_branches,
        "verified_angles": len(angles_q),
        "interval_prescreen_dirs_verified": total_iv_dirs,
        "max_exact_dual_bound": float(global_max_u),
        "tau_poly_exact": float(tau_poly_exact),
        "exact_margin_j_upper": float(global_max_u / cos_pi_k_lo - tau_q),
        "max_ns_residual": float(global_max_resid),
    }
    if cfg_dict.get("continuous_angle_cert", False):
        out_info["tau_cont_margin_exact_hi"] = float(cont_margin_hi)
        out_info["tau_cont_margin_recheck_abs_err"] = float(cont_margin_err)
    return True, out_info


def verify_ddct_certificate(entry: Dict[str, Any]) -> Tuple[bool, Dict[str, Any]]:
    """
    Verify an EM-DDCT continuous deformation region certificate in exact Fraction arithmetic:
      - Verifies exact rational partition of the parameter polytope into sub-boxes.
      - For each sub-region and each angle u, builds the macro-box relaxation A_Q x <= b_Q(p)
        and verifies the affine dual bound U_exact(v) <= tau_poly_exact at EVERY vertex v.
    """
    cfg_dict = entry["config"]
    k_gon = int(entry["k_gon"])
    tau_q = _frac(cfg_dict["tau"])
    weights_q = [_frac(w) for w in cfg_dict["weights"]]
    angles_q = [_frac(u) for u in cfg_dict["sidelobe_angles_u"]]
    root_param_box = [(_frac(lo), _frac(hi)) for lo, hi in entry["param_region_box"]]
    local_half_widths = [_frac(r) for r in entry["local_half_widths"]]

    cos_mids, sin_mids, obj_err, cos_pi_k_lo = _polygon_rational_constants(k_gon, sum(weights_q, Fraction(0)))
    tau_poly_exact = tau_q * cos_pi_k_lo

    # Verify parameter region partition
    sub_param_boxes = [
        [(_frac(lo), _frac(hi)) for lo, hi in reg["param_sub_box"]]
        for reg in entry["region_certificates"]
    ]
    ok_part, part_msg = _verify_box_partition(root_param_box, sub_param_boxes)
    if not ok_part:
        return False, {"error": f"DDCT parameter region partition failed: {part_msg}"}

    total_vertices_checked = 0
    global_max_u = Fraction(-10**9)

    for reg, p_box in zip(entry["region_certificates"], sub_param_boxes):
        m_modes = len(p_box)
        # Enclosing macro-box of d for all p in p_box: [p_lo - rho, p_hi + rho]
        macro_box = [(p_box[m][0] - local_half_widths[m], p_box[m][1] + local_half_widths[m]) for m in range(m_modes)]

        # Enumerate all 2^M vertices of p_box
        vertices: List[List[Fraction]] = []
        for mask in range(1 << m_modes):
            v = [p_box[m][1] if (mask & (1 << m)) else p_box[m][0] for m in range(m_modes)]
            vertices.append(v)

        angle_certs = reg["angle_certificates"]
        if len(angle_certs) != len(angles_q):
            return False, {"error": "DDCT angle certificate count mismatch"}

        for ua, ac in zip(angles_q, angle_certs):
            # Build macro-box relaxation ONCE; its first 2M rows are d_m <= p_m + rho_m, -d_m <= -(p_m - rho_m)
            # We verify at every vertex v by evaluating the affine RHS b_Q(v) with the SAME duals_k!
            # Soundness: A_Q is built on macro_box (valid for every d in every local box B(p) subset macro_box).
            # At vertex v, B(v) = [v - rho, v + rho] subset macro_box, and b_Q(p) is affine in p.
            n = int(cfg_dict["n_elements"])
            modes_q = [[_frac(v) for v in mode] for mode in cfg_dict["deformation_modes"]]
            n_vars = m_modes + 2 * n

            # Build macro-box A_Q and base b_Q (rows >= 2M are independent of p; rows 0..2M-1 are affine in p)
            # Reuse exact macro-box construction by calling helper on macro_box for rows >= 2M:
            delta_lo = [Fraction(0)] * n
            delta_hi = [Fraction(0)] * n
            for m in range(m_modes):
                d_l, d_h = macro_box[m]
                for i in range(n):
                    p_mi = modes_q[m][i]
                    delta_lo[i] += min(p_mi * d_l, p_mi * d_h)
                    delta_hi[i] += max(p_mi * d_l, p_mi * d_h)
            delta_mid = [(delta_lo[i] + delta_hi[i]) / 2 for i in range(n)]
            delta_half = [(delta_hi[i] - delta_lo[i]) / 2 for i in range(n)]
            theta_ivs = compute_nominal_phase_intervals(cfg_dict, ua)

            static_rows: List[Tuple[List[Tuple[int, Fraction]], Fraction]] = []
            for i in range(n):
                c_idx = m_modes + i
                s_idx = m_modes + n + i
                h = delta_half[i]
                phi_mid_iv = (theta_ivs[i][0] + delta_mid[i], theta_ivs[i][1] + delta_mid[i])
                cm_iv, sm_iv = cos_sin_interval(phi_mid_iv)
                cm, cm_rad = _iv_mid_rad(cm_iv)
                sm, sm_rad = _iv_mid_rad(sm_iv)
                rem = (h * h) / 2
                pad_c = cm_rad + sm_rad * h
                pad_s = sm_rad + cm_rad * h

                r1 = [(c_idx, Fraction(1))] + [(m, sm * modes_q[m][i]) for m in range(m_modes) if modes_q[m][i] != 0]
                static_rows.append((r1, cm + sm * delta_mid[i] + rem + pad_c))
                static_rows.append(([(c, -v) for c, v in r1], -cm - sm * delta_mid[i] + rem + pad_c))
                r3 = [(s_idx, Fraction(1))] + [(m, -cm * modes_q[m][i]) for m in range(m_modes) if modes_q[m][i] != 0]
                static_rows.append((r3, sm - cm * delta_mid[i] + rem + pad_s))
                static_rows.append(([(c, -v) for c, v in r3], -sm + cm * delta_mid[i] + rem + pad_s))

                if h <= HALF_PI_LO - Fraction(1, 10**9):
                    ch_iv, _ = cos_sin_interval((h, h))
                    static_rows.append(([(c_idx, -cm), (s_idx, -sm)], -ch_iv[0] + cm_rad + sm_rad))
                for shift in (Fraction(0), -h, h):
                    pt_iv = (phi_mid_iv[0] + shift, phi_mid_iv[1] + shift)
                    ct_iv, st_iv = cos_sin_interval(pt_iv)
                    ct, ct_rad = _iv_mid_rad(ct_iv)
                    st, st_rad = _iv_mid_rad(st_iv)
                    static_rows.append(([(c_idx, ct), (s_idx, st)], Fraction(1) + ct_rad + st_rad))

            n_total_rows = 2 * m_modes + len(static_rows)
            lb_macro = [macro_box[m][0] for m in range(m_modes)] + [Fraction(-1)] * (2 * n)
            ub_macro = [macro_box[m][1] for m in range(m_modes)] + [Fraction(1)] * (2 * n)

            duals_k = ac["duals"]
            for k in range(k_gon):
                lam_raw = duals_k[k]
                if len(lam_raw) != n_total_rows:
                    return False, {"error": "DDCT dual length mismatch"}
                lam_q = [_frac(x) for x in lam_raw]
                if any(x < 0 for x in lam_q):
                    return False, {"error": "Negative DDCT dual multiplier"}

                # Compute A^T lam and static part of lam^T b ONCE
                at_lam = [Fraction(0)] * n_vars
                for m in range(m_modes):
                    at_lam[m] += lam_q[2 * m] - lam_q[2 * m + 1]
                static_lam_b = Fraction(0)
                for r_idx, (entries, rhs_val) in enumerate(static_rows):
                    l_val = lam_q[2 * m_modes + r_idx]
                    if l_val == 0:
                        continue
                    static_lam_b += l_val * rhs_val
                    for col, a_val in entries:
                        at_lam[col] += l_val * a_val

                # Neumaier-Shcherbina residual over macro_box (sound for ALL p in p_box!)
                resid_term = Fraction(0)
                for j in range(n_vars):
                    if j < m_modes:
                        q_j = Fraction(0)
                    elif j < m_modes + n:
                        q_j = weights_q[j - m_modes] * cos_mids[k]
                    else:
                        q_j = weights_q[j - m_modes - n] * sin_mids[k]
                    r_j = q_j - at_lam[j]
                    resid_term += max(r_j * lb_macro[j], r_j * ub_macro[j])

                # Evaluate affine vertex bound at EVERY vertex v of p_box
                for v in vertices:
                    dyn_lam_b = Fraction(0)
                    for m in range(m_modes):
                        dyn_lam_b += lam_q[2 * m] * (v[m] + local_half_widths[m])
                        dyn_lam_b += lam_q[2 * m + 1] * (-(v[m] - local_half_widths[m]))
                    u_v = dyn_lam_b + static_lam_b + resid_term + obj_err
                    if u_v > tau_poly_exact:
                        return False, {
                            "error": (
                                f"DDCT vertex check FAILED at u={float(ua)}, v={[float(x) for x in v]}: "
                                f"U={float(u_v):.12f} > tau_poly={float(tau_poly_exact):.12f}"
                            )
                        }
                    if u_v > global_max_u:
                        global_max_u = u_v
        total_vertices_checked += len(vertices)

    return True, {
        "passed": True,
        "sub_regions_verified": len(entry["region_certificates"]),
        "total_polytope_vertices_checked": total_vertices_checked,
        "max_exact_vertex_bound": float(global_max_u),
        "tau_poly_exact": float(tau_poly_exact),
        "exact_margin_j_upper": float(global_max_u / cos_pi_k_lo - tau_q),
    }


def verify_theory_perfect_null(entry: Dict[str, Any]) -> Tuple[bool, Dict[str, Any]]:
    """
    Independent exact Fraction verifier for EM-T Stage 1 perfect-null rational counterexample:
      u_0 = 0, u_s = 0.25 (spatial frequency 2*pi*n*u_s = n*pi/2),
      J(theta) = Re(AF(u_s; theta)) - rho_SL * Re(AF(u_0; theta)),
      with theta_n in [-bar_theta_n, +bar_theta_n], bar_theta_n = pi / 2^{b_n+1} + 4*pi*eps_z_n.
    """
    a_q = [_frac(x) for x in entry["weights"]]
    bits = [int(b) for b in entry["bit_allocation"]]
    eps_z_q = [_frac(x) for x in entry["eps_z"]]
    rho_sl = _frac(entry["rho_sl"])
    claimed = entry["status"]

    # Exact rational interval for bar_theta_n = (1 / 2^{b_n+1} + 4 * eps_z_n) * pi
    bar_theta_ivs: List[Tuple[Fraction, Fraction]] = []
    for bn, ez in zip(bits, eps_z_q):
        coeff = Fraction(1, 1 << (bn + 1)) + 4 * abs(ez)
        bar_theta_ivs.append(interval_scale(coeff, (PI_LO, PI_HI)))

    if claimed == "THEORY_PERFECT_NULL_COLLISION":
        # Witness theta_n = sign_n * bar_theta_n (specified via rational pi-multipliers)
        pi_mults = [_frac(m) for m in entry["witness_pi_multipliers"]]
        j_lo = Fraction(0)
        j_hi = Fraction(0)
        for n, (an, mult, bt_iv) in enumerate(zip(a_q, pi_mults, bar_theta_ivs)):
            # Verify |mult| <= 1/2^{b_n+1} + 4*eps_z_n strictly
            max_coeff = Fraction(1, 1 << (bits[n] + 1)) + 4 * abs(eps_z_q[n])
            if abs(mult) > max_coeff:
                return False, {"error": f"Witness theta[{n}] exceeds bar_theta bound"}
            t_iv = interval_scale(mult, (PI_LO, PI_HI))
            c0_iv, s0_iv = cos_sin_interval(t_iv)
            # cos(n*pi/2 + t)
            r = n % 4
            if r == 0:
                cs_iv = c0_iv
            elif r == 1:
                cs_iv = (-s0_iv[1], -s0_iv[0])
            elif r == 2:
                cs_iv = (-c0_iv[1], -c0_iv[0])
            else:
                cs_iv = s0_iv
            # a_n * (cos(n*pi/2 + t) - rho_sl * cos(t))
            diff_iv = interval_sub(cs_iv, interval_scale(rho_sl, c0_iv))
            term_iv = interval_scale(an, diff_iv)
            j_lo += term_iv[0]
            j_hi += term_iv[1]

        j_float = float(entry["j_float_reported"])
        recheck_err = abs(j_float - 0.5 * (float(j_lo) + float(j_hi)))
        passed = j_lo > Fraction(0)
        return passed, {
            "passed": passed,
            "j_exact_lo": float(j_lo),
            "j_exact_hi": float(j_hi),
            "j_float_reported": j_float,
            "rational_recheck_abs_err": recheck_err,
            "meets_emt_bound_2_184": float(j_lo) >= 2.184,
        }

    elif claimed == "THEORY_PERFECT_NULL_SEPARATED":
        # Exact element-wise separable upper bound on max_{t in [-bar_t, bar_t]} a_n*(cos(n*pi/2 + t) - rho_sl*cos(t))
        # Using exact monotonicity on [0, pi/2]:
        #   r==0: (1 - rho_sl)*cos(t) <= (1 - rho_sl)
        #   r==2: -(1 + rho_sl)*cos(t) <= -(1 + rho_sl)*cos_lo(bar_t_hi)
        #   r==1: -sin(t) - rho_sl*cos(t) <= sin_hi(bar_t_hi) - rho_sl*cos_lo(bar_t_hi)  (for bar_t <= atan(1/rho_sl))
        #   r==3:  sin(t) - rho_sl*cos(t) <= sin_hi(bar_t_hi) - rho_sl*cos_lo(bar_t_hi)  (same by symmetry)
        # Note: d/dt (sin t - rho cos t) = cos t + rho sin t > 0 on [0, pi/2], and on [-pi/2, 0] value <= -rho*cos(0) < sin(bar_t) - rho*cos(bar_t)
        # Wait: at t=0, value is -rho; at t=bar_t, value is sin(bar_t) - rho*cos(bar_t). Since cos t + rho sin t > 0 on [0, pi/2],
        # max on [0, bar_t] is at t = bar_t, and on [-bar_t, 0] sin t <= 0 so max is <= max(-rho*cos(bar_t), -rho) <= sin(bar_t) - rho*cos(bar_t)!
        # For r==1, substitute s = -t => sin(s) - rho*cos(s), identical exact maximum!
        j_hi = Fraction(0)
        for n, (an, bt_iv) in enumerate(zip(a_q, bar_theta_ivs)):
            bt_hi = bt_iv[1]
            if bt_hi > HALF_PI_LO:
                return False, {"error": f"Element {n} bar_theta exceeds pi/2"}
            c_iv, s_iv = cos_sin_interval((bt_hi, bt_hi))
            r = n % 4
            if r == 0:
                term_hi = an * (Fraction(1) - rho_sl)
            elif r == 2:
                term_hi = an * (-(Fraction(1) + rho_sl) * c_iv[0])
            else:
                # Exact global max on [-bt_hi, bt_hi] for bt_hi <= pi/2 is at endpoint: sin(bt_hi) - rho_sl*cos(bt_hi)
                # (also compare against t=-bt_hi where sin <= 0, strictly smaller than sin(bt_hi) >= 0)
                term_hi = an * (s_iv[1] - rho_sl * c_iv[0])
            j_hi += term_hi

        j_float = float(entry["j_float_reported"])
        recheck_err = abs(j_float - float(j_hi))
        passed = j_hi <= Fraction(0)
        return passed, {
            "passed": passed,
            "j_exact_upper": float(j_hi),
            "j_float_reported": j_float,
            "rational_recheck_abs_err": recheck_err,
            "meets_emt_bound_neg_0_405": float(j_hi) <= -0.405,
        }

    return False, {"error": f"Unknown theory status: {claimed}"}


def _cos_interval_minmax_exact(psi_lo: Fraction, psi_hi: Fraction) -> Tuple[Fraction, Fraction]:
    """Provably sound exact Fraction (c_min_lo, c_max_hi) of cos(t) on [psi_lo, psi_hi]."""
    c_max = _cos_interval_max_exact(psi_lo, psi_hi)
    # Min of cos(t) = -max of cos(t - pi)
    c_min = -_cos_interval_max_exact(psi_lo - PI_HI, psi_hi - PI_LO)
    return c_min, c_max


def _compute_2d_nominal_phase_intervals(
    cfg_dict: Dict[str, Any],
    u_q: Fraction,
    v_q: Fraction,
    feed_cache: Optional[List[Tuple[Fraction, Fraction]]] = None,
) -> List[Tuple[Fraction, Fraction]]:
    """Exact rational intervals of 2D nominal phase 2*pi*(x_n*u + y_n*v) + phi_feed_n + psi_n."""
    nx = int(cfg_dict["nx"])
    ny = int(cfg_dict["ny"])
    spacing = _frac(cfg_dict["spacing_wl"])
    focal_ratio = _frac(cfg_dict["focal_ratio"])
    bits = [int(b) for b in cfg_dict["bit_allocation"]]
    phase_idx = [int(i) for i in cfg_dict["phase_indices"]]
    aperture = Fraction(max(nx, ny)) * spacing
    focal_len = focal_ratio * aperture

    theta_ivs: List[Tuple[Fraction, Fraction]] = []
    idx = 0
    for ix in range(nx):
        x_i = (Fraction(ix) - Fraction(nx - 1, 2)) * spacing
        for iy in range(ny):
            y_i = (Fraction(iy) - Fraction(ny - 1, 2)) * spacing
            steer_iv = interval_scale(x_i * u_q + y_i * v_q, (TWO_PI_LO, TWO_PI_HI))
            if feed_cache is not None:
                feed_iv = feed_cache[idx]
            elif focal_ratio > 0:
                r_iv = rational_sqrt_interval(focal_len * focal_len + x_i * x_i + y_i * y_i, bits=64)
                diff_iv = (r_iv[0] - focal_len, r_iv[1] - focal_len)
                feed_iv = interval_mul((-TWO_PI_HI, -TWO_PI_LO), diff_iv)
            else:
                feed_iv = (Fraction(0), Fraction(0))
            levels = 1 << bits[idx]
            psi_iv = interval_scale(Fraction(phase_idx[idx] % levels, levels), (TWO_PI_LO, TWO_PI_HI))
            theta_ivs.append(interval_add(interval_add(steer_iv, feed_iv), psi_iv))
            idx += 1
    return theta_ivs


def _precompute_2d_feed_cache(cfg_dict: Dict[str, Any]) -> List[Tuple[Fraction, Fraction]]:
    nx = int(cfg_dict["nx"])
    ny = int(cfg_dict["ny"])
    spacing = _frac(cfg_dict["spacing_wl"])
    focal_ratio = _frac(cfg_dict["focal_ratio"])
    aperture = Fraction(max(nx, ny)) * spacing
    focal_len = focal_ratio * aperture
    out: List[Tuple[Fraction, Fraction]] = []
    for ix in range(nx):
        x_i = (Fraction(ix) - Fraction(nx - 1, 2)) * spacing
        for iy in range(ny):
            y_i = (Fraction(iy) - Fraction(ny - 1, 2)) * spacing
            if focal_ratio > 0:
                r_iv = rational_sqrt_interval(focal_len * focal_len + x_i * x_i + y_i * y_i, bits=64)
                diff_iv = (r_iv[0] - focal_len, r_iv[1] - focal_len)
                out.append(interval_mul((-TWO_PI_HI, -TWO_PI_LO), diff_iv))
            else:
                out.append((Fraction(0), Fraction(0)))
    return out


def verify_2d_lossy_collision(entry: Dict[str, Any]) -> Tuple[bool, Dict[str, Any]]:
    """Verify a 2D lossy ellipsoid COLLISION witness strictly in pure Fraction arithmetic."""
    cfg = entry["config"]
    w = entry["witness"]
    u_q = _frac(w["u"])
    v_q = _frac(w["v"])
    d_q = [_frac(x) for x in w["d"]]
    rho_q = [_frac(x) for x in w["rho_vec"]]
    tau_q = _frac(cfg["tau_eff"])
    rho_lo = _frac(cfg["rho_lo"])
    rho_hi = _frac(cfg["rho_hi"])
    gamma_q = _frac(cfg["gamma_therm"])
    dd_q = [_frac(x) for x in cfg["mode_half_widths"]]
    weights_q = [_frac(x) for x in cfg["weights"]]
    modes_q = [[_frac(v) for v in m] for m in cfg["deformation_modes"]]

    # 1. Check d* inside box AND thermoelastic ellipsoid
    ellip_sum = Fraction(0)
    for m, (dm, ddm) in enumerate(zip(d_q, dd_q)):
        if abs(dm) > ddm:
            return False, {"error": f"2D witness d[{m}] out of box"}
        if ddm > 0:
            ratio = dm / ddm
            ellip_sum += ratio * ratio
    if ellip_sum > gamma_q * gamma_q:
        return False, {"error": f"2D witness outside thermoelastic ellipsoid: {float(ellip_sum)} > {float(gamma_q*gamma_q)}"}

    # 2. Check rho_n in [rho_lo, rho_hi]
    for i, ri in enumerate(rho_q):
        if not (rho_lo <= ri <= rho_hi):
            return False, {"error": f"2D witness rho[{i}] out of [{float(rho_lo)}, {float(rho_hi)}]"}

    # 3. Exact nonlinear 2D lossy complex array factor
    theta_ivs = _compute_2d_nominal_phase_intervals(cfg, u_q, v_q)
    n = int(cfg["nx"]) * int(cfg["ny"])
    re_iv = (Fraction(0), Fraction(0))
    im_iv = (Fraction(0), Fraction(0))
    for i in range(n):
        delta_i = sum((modes_q[m][i] * d_q[m] for m in range(len(d_q))), Fraction(0))
        phi_iv = (theta_ivs[i][0] + delta_i, theta_ivs[i][1] + delta_i)
        c_iv, s_iv = cos_sin_interval(phi_iv)
        scale_i = weights_q[i] * rho_q[i]
        re_iv = interval_add(re_iv, interval_scale(scale_i, c_iv))
        im_iv = interval_add(im_iv, interval_scale(scale_i, s_iv))

    re_min = Fraction(0) if (re_iv[0] <= 0 <= re_iv[1]) else min(abs(re_iv[0]), abs(re_iv[1]))
    im_min = Fraction(0) if (im_iv[0] <= 0 <= im_iv[1]) else min(abs(im_iv[0]), abs(im_iv[1]))
    re_max = max(abs(re_iv[0]), abs(re_iv[1]))
    im_max = max(abs(im_iv[0]), abs(im_iv[1]))
    mag2_lo = re_min * re_min + im_min * im_min
    mag2_hi = re_max * re_max + im_max * im_max

    passed = mag2_lo > tau_q * tau_q
    mag_lo_f = math.sqrt(float(mag2_lo))
    mag_hi_f = math.sqrt(float(mag2_hi))
    recheck_err = abs(float(w["af_mag"]) - 0.5 * (mag_lo_f + mag_hi_f))
    return passed, {
        "passed": passed,
        "af_mag_exact_lo": mag_lo_f,
        "tau_eff": float(tau_q),
        "j_exact_lo": mag_lo_f - float(tau_q),
        "j_float_reported": float(w["margin_j"]),
        "recheck_abs_err": recheck_err,
    }


def verify_decomposed_dual_certificate(entry: Dict[str, Any]) -> Tuple[bool, Dict[str, Any]]:
    """
    Independent exact Fraction verifier for EM-T S4A (lossy annular sector hull + thermoelastic
    ellipsoid) & S4B (EM-U7 subarray weak dual decomposition with exact zero-sum nu_g).
    """
    cfg = entry["config"]
    nx = int(cfg["nx"])
    ny = int(cfg["ny"])
    n = nx * ny
    k_gon = int(entry["k_gon"])
    tau_q = _frac(cfg["tau_eff"])
    rho_lo = _frac(cfg["rho_lo"])
    rho_hi = _frac(cfg["rho_hi"])
    drho = rho_hi - rho_lo
    gamma_q = _frac(cfg["gamma_therm"])
    dd_q = [_frac(x) for x in cfg["mode_half_widths"]]
    m_modes = len(dd_q)
    weights_q = [_frac(x) for x in cfg["weights"]]
    modes_q = [[_frac(v) for v in m] for m in cfg["deformation_modes"]]
    subarrays: List[List[int]] = entry["subarrays"]
    n_groups = len(subarrays)

    # Verify exact partition of {0..N-1} into subarrays
    seen = sorted(i for grp in subarrays for i in grp)
    if seen != list(range(n)):
        return False, {"error": "Subarrays do not form an exact partition of {0..N-1}"}

    # Compute provably sound outward UPPER bound on element phase half-width h_ellip_hi[i]
    h_ellip_hi: List[Fraction] = []
    for i in range(n):
        h_box_i = sum((abs(modes_q[m][i]) * dd_q[m] for m in range(m_modes)), Fraction(0))
        sum_sq = sum(((modes_q[m][i] * dd_q[m]) ** 2 for m in range(m_modes)), Fraction(0))
        _, sq_hi = rational_sqrt_interval(sum_sq, bits=64)
        h_ellip_hi.append(min(h_box_i, gamma_q * sq_hi))

    half_ang_iv = interval_scale(Fraction(1, k_gon), (PI_LO, PI_HI))
    cos_pi_k_iv, _ = cos_sin_interval(half_ang_iv)
    cos_pi_k_lo = cos_pi_k_iv[0]
    tau_poly_exact = tau_q * cos_pi_k_lo

    feed_cache = _precompute_2d_feed_cache(cfg)
    alpha_ivs = [interval_scale(Fraction(k, k_gon), (TWO_PI_LO, TWO_PI_HI)) for k in range(k_gon)]

    verified_dirs = 0
    verified_decomposed_lps = 0
    verified_zero_sums = 0
    global_max_u = Fraction(-10**9)

    for ac in entry["angle_certificates"]:
        u_q = _frac(ac["u"])
        v_q = _frac(ac["v"])
        theta_ivs = _compute_2d_nominal_phase_intervals(cfg, u_q, v_q, feed_cache=feed_cache)
        dirs = ac["directions"]
        if len(dirs) != k_gon:
            return False, {"error": f"Direction count mismatch at ({float(u_q)}, {float(v_q)})"}

        for d_cert in dirs:
            k = int(d_cert["k"])
            alpha_iv = alpha_ivs[k]
            mode = d_cert["mode"]

            if mode == "interval":
                u_iv = Fraction(0)
                for i in range(n):
                    psi_lo = theta_ivs[i][0] - h_ellip_hi[i] - alpha_iv[1]
                    psi_hi = theta_ivs[i][1] + h_ellip_hi[i] - alpha_iv[0]
                    c_max = _cos_interval_max_exact(psi_lo, psi_hi)
                    z_max = rho_hi * c_max if c_max >= 0 else rho_lo * c_max
                    u_iv += weights_q[i] * z_max
                if u_iv > tau_poly_exact:
                    return False, {"error": f"2D lossy interval check FAILED at k={k}: {float(u_iv)} > {float(tau_poly_exact)}"}
                if u_iv > global_max_u:
                    global_max_u = u_iv
                verified_dirs += 1
                continue

            if mode != "decomposed_lp":
                return False, {"error": f"Unknown 2D direction mode: {mode}"}

            # 1. Verify EXACT rational zero-sum: sum_{g=1}^G nu_g == 0
            nu_q = [[_frac(x) for x in row] for row in d_cert["nu_zero_sum"]]
            if len(nu_q) != n_groups:
                return False, {"error": "nu_zero_sum group count mismatch"}
            for m in range(m_modes):
                if sum((nu_q[g][m] for g in range(n_groups)), Fraction(0)) != Fraction(0):
                    return False, {"error": f"Zero-sum condition VIOLATED on mode {m}"}
            verified_zero_sums += 1

            # 2. Verify each subarray's lossy annular hull LP dual bound and sum
            total_u_exact = Fraction(0)
            for g in range(n_groups):
                elems_g = subarrays[g]
                n_g = len(elems_g)
                n_vars = m_modes + n_g
                lb_g = [-dd_q[m] for m in range(m_modes)] + [-rho_hi] * n_g
                ub_g = [dd_q[m] for m in range(m_modes)] + [rho_hi] * n_g

                rows: List[Tuple[List[Tuple[int, Fraction]], Fraction]] = []
                for m in range(m_modes):
                    rows.append(([(m, Fraction(1))], dd_q[m]))
                    rows.append(([(m, Fraction(-1))], dd_q[m]))

                meta_g = d_cert["subarray_hull_meta"][g]
                for local_i, em in enumerate(meta_g):
                    gi = int(em["elem_idx"])
                    z_col = m_modes + local_i
                    pm = int(em["period_m"])
                    region = str(em["region"])

                    psi_base_iv = interval_sub(theta_ivs[gi], alpha_iv)
                    shift_iv = interval_scale(Fraction(pm), (TWO_PI_LO, TWO_PI_HI))
                    phi_base_iv = interval_sub(psi_base_iv, shift_iv)
                    phi_lo = phi_base_iv[0] - h_ellip_hi[gi]
                    phi_hi = phi_base_iv[1] + h_ellip_hi[gi]
                    max_abs_phi = max(abs(phi_lo), abs(phi_hi))

                    c_lo_iv, _ = cos_sin_interval((phi_lo, phi_lo))
                    c_hi_iv, _ = cos_sin_interval((phi_hi, phi_hi))
                    c_min_ex, c_max_ex = _cos_interval_minmax_exact(phi_lo, phi_hi)

                    # Verify region soundness; fall back to mixed bias if boundary crosses 0 in exact Fraction
                    eff_region = region
                    if region == "pos" and c_min_ex < 0:
                        eff_region = "mixed"
                    elif region == "neg" and c_max_ex > 0:
                        eff_region = "mixed"

                    for ln in em["lines"]:
                        is_upper = bool(ln["is_upper"])
                        kind = str(ln["kind"])
                        if kind == "const":
                            if is_upper:
                                c_m = _cos_interval_max_exact(phi_lo, phi_hi)
                                z_m = rho_hi * c_m if c_m >= 0 else rho_lo * c_m
                                rows.append(([(z_col, Fraction(1))], z_m))
                            else:
                                rows.append(([(z_col, Fraction(-1))], rho_hi))
                            continue

                        if kind == "tangent":
                            p_q = _frac(ln["p_reduced"])
                            cp_iv, sp_iv = cos_sin_interval((p_q, p_q))
                            k_iv = (-sp_iv[1], -sp_iv[0])
                            b_iv = interval_add(cp_iv, interval_scale(p_q, sp_iv))
                            k_q, k_rad = _iv_mid_rad(k_iv)
                            b_q, b_rad = _iv_mid_rad(b_iv)
                            pad = k_rad * max_abs_phi + b_rad
                            if is_upper:
                                if not (-HALF_PI_HI <= p_q <= HALF_PI_HI):
                                    return False, {"error": "Invalid lossy upper tangent"}
                                pad += max(Fraction(0), c_lo_iv[1] - (k_q * phi_lo + b_q + pad), c_hi_iv[1] - (k_q * phi_hi + b_q + pad))
                            else:
                                if not (p_q >= HALF_PI_LO or p_q <= -HALF_PI_LO):
                                    return False, {"error": "Invalid lossy lower tangent"}
                                pad += max(Fraction(0), (k_q * phi_lo + b_q - pad) - c_lo_iv[0], (k_q * phi_hi + b_q - pad) - c_hi_iv[0])
                        elif kind == "secant":
                            width = phi_hi - phi_lo
                            diff_c_iv = interval_sub(c_hi_iv, c_lo_iv)
                            k_iv = (diff_c_iv[0] / width, diff_c_iv[1] / width)
                            b_iv = interval_sub(c_lo_iv, interval_scale(phi_lo, k_iv))
                            k_q, k_rad = _iv_mid_rad(k_iv)
                            b_q, b_rad = _iv_mid_rad(b_iv)
                            pad = k_rad * max_abs_phi + b_rad
                            if is_upper:
                                pad += max(Fraction(0), c_lo_iv[1] - (k_q * phi_lo + b_q + pad), c_hi_iv[1] - (k_q * phi_hi + b_q + pad))
                            else:
                                pad += max(Fraction(0), (k_q * phi_lo + b_q - pad) - c_lo_iv[0], (k_q * phi_hi + b_q - pad) - c_hi_iv[0])
                        else:
                            return False, {"error": f"Unknown lossy hull kind {kind}"}

                        # Apply exact S4A lossy annular sector scaling + bias
                        if eff_region == "pos":
                            scale = rho_hi if is_upper else rho_lo
                            bias = Fraction(0)
                        elif eff_region == "neg":
                            scale = rho_lo if is_upper else rho_hi
                            bias = Fraction(0)
                        else:
                            scale = rho_hi
                            bias = drho * max(Fraction(0), -c_min_ex) if is_upper else drho * max(Fraction(0), c_max_ex)

                        k_eff = scale * k_q
                        b_eff = scale * b_q
                        pad_eff = scale * pad + bias
                        k_phi_base_iv = interval_scale(k_eff, phi_base_iv)
                        if is_upper:
                            rhs_val = k_phi_base_iv[1] + b_eff + pad_eff
                            entries = [(z_col, Fraction(1))] + [
                                (m, -k_eff * modes_q[m][gi]) for m in range(m_modes) if modes_q[m][gi] != 0 and k_eff != 0
                            ]
                            rows.append((entries, rhs_val))
                        else:
                            rhs_val = -k_phi_base_iv[0] - b_eff + pad_eff
                            entries = [(z_col, Fraction(-1))] + [
                                (m, k_eff * modes_q[m][gi]) for m in range(m_modes) if modes_q[m][gi] != 0 and k_eff != 0
                            ]
                            rows.append((entries, rhs_val))

                lam_raw = d_cert["subarray_duals"][g]
                if len(lam_raw) != len(rows):
                    return False, {"error": f"Subarray {g} dual length mismatch: {len(lam_raw)} != {len(rows)}"}
                lam_q = [_frac(x) for x in lam_raw]
                if any(x < 0 for x in lam_q):
                    return False, {"error": f"Negative dual in subarray {g}"}

                at_lam = [Fraction(0)] * n_vars
                lam_b = Fraction(0)
                for r_idx, (entries, rhs_val) in enumerate(rows):
                    lv = lam_q[r_idx]
                    if lv == 0:
                        continue
                    lam_b += lv * rhs_val
                    for col, av in entries:
                        at_lam[col] += lv * av

                resid_g = Fraction(0)
                for j in range(n_vars):
                    q_j = nu_q[g][j] if j < m_modes else weights_q[elems_g[j - m_modes]]
                    rj = q_j - at_lam[j]
                    resid_g += max(rj * lb_g[j], rj * ub_g[j])
                total_u_exact += lam_b + resid_g

            if total_u_exact > tau_poly_exact:
                return False, {
                    "error": f"EM-U7 decomposed bound FAILED at ({float(u_q)},{float(v_q)},k={k}): {float(total_u_exact)} > {float(tau_poly_exact)}"
                }
            if total_u_exact > global_max_u:
                global_max_u = total_u_exact
            verified_dirs += 1
            verified_decomposed_lps += 1

    return True, {
        "passed": True,
        "verified_angles": len(entry["angle_certificates"]),
        "verified_directions": verified_dirs,
        "verified_decomposed_lps": verified_decomposed_lps,
        "verified_zero_sum_conditions": verified_zero_sums,
        "max_exact_dual_bound": float(global_max_u),
        "tau_poly_exact": float(tau_poly_exact),
        "exact_margin_j_upper": float(global_max_u / cos_pi_k_lo - tau_q),
    }


def _verify_inflection_split_lossy_line(
    ln: Dict[str, Any],
    eff_region: str,
    phi_lo: Fraction,
    phi_hi: Fraction,
    c_lo_iv: Tuple[Fraction, Fraction],
    c_hi_iv: Tuple[Fraction, Fraction],
    c_min_ex: Fraction,
    c_max_ex: Fraction,
    rho_lo: Fraction,
    rho_hi: Fraction,
) -> Tuple[Fraction, Fraction, Fraction]:
    """
    Reconstruct and verify one lossy hull line (either standard pos/neg/mixed or Patch-P0
    inflection-split lossy_tangent / lossy_secant) in exact Fraction arithmetic.
    Returns (k_eff, b_eff, pad_eff) such that:
      is_upper=True  => rho * cos(phi) <= k_eff * phi + b_eff + pad_eff  for all phi in [phi_lo, phi_hi], rho in [rho_lo, rho_hi]
      is_upper=False => rho * cos(phi) >= k_eff * phi + b_eff - pad_eff  for all phi in [phi_lo, phi_hi], rho in [rho_lo, rho_hi]
    """
    is_upper = bool(ln["is_upper"])
    kind = str(ln["kind"])
    max_abs_phi = max(abs(phi_lo), abs(phi_hi))
    drho = rho_hi - rho_lo

    if kind == "lossy_tangent":
        # Patch-P0 inflection-split tangent to rho_hi * cos(p)
        p_q = _frac(ln["p_reduced"])
        cp_iv, sp_iv = cos_sin_interval((p_q, p_q))
        k_iv = (-rho_hi * sp_iv[1], -rho_hi * sp_iv[0])
        b_iv = interval_scale(rho_hi, interval_add(cp_iv, interval_scale(p_q, sp_iv)))
        k_q, k_rad = _iv_mid_rad(k_iv)
        b_q, b_rad = _iv_mid_rad(b_iv)
        pad = k_rad * max_abs_phi + b_rad

        # Exact piecewise lossy boundary values at endpoints phi_lo, phi_hi:
        #   y_hi(phi) = rho_hi*cos(phi) if cos>=0 else rho_lo*cos(phi)
        #   y_lo(phi) = rho_lo*cos(phi) if cos>=0 else rho_hi*cos(phi)
        y_lo_hi = rho_hi * c_lo_iv[1] if c_lo_iv[1] >= 0 else rho_lo * c_lo_iv[1]
        y_hi_hi = rho_hi * c_hi_iv[1] if c_hi_iv[1] >= 0 else rho_lo * c_hi_iv[1]
        y_lo_lo = rho_lo * c_lo_iv[0] if c_lo_iv[0] >= 0 else rho_hi * c_lo_iv[0]
        y_hi_lo = rho_lo * c_hi_iv[0] if c_hi_iv[0] >= 0 else rho_hi * c_hi_iv[0]

        if is_upper:
            if not (-HALF_PI_HI <= p_q <= HALF_PI_HI):
                raise ValueError("Invalid inflection-split upper lossy_tangent")
            pad += max(Fraction(0), y_lo_hi - (k_q * phi_lo + b_q + pad), y_hi_hi - (k_q * phi_hi + b_q + pad))
        else:
            if not (p_q >= HALF_PI_LO or p_q <= -HALF_PI_LO):
                raise ValueError("Invalid inflection-split lower lossy_tangent")
            pad += max(Fraction(0), (k_q * phi_lo + b_q - pad) - y_lo_lo, (k_q * phi_hi + b_q - pad) - y_hi_lo)
        return k_q, b_q, pad

    if kind == "lossy_secant":
        # Patch-P0 inflection-split secant connecting exact piecewise lossy endpoints
        width = phi_hi - phi_lo
        if eff_region == "split_pos_halfpi":
            # phi_lo < +pi/2 < phi_hi => cos(phi_lo) >= 0, cos(phi_hi) <= 0
            if is_upper:
                y_lo_iv = interval_scale(rho_hi, c_lo_iv)
                y_hi_iv = interval_scale(rho_lo, c_hi_iv)
            else:
                y_lo_iv = interval_scale(rho_lo, c_lo_iv)
                y_hi_iv = interval_scale(rho_hi, c_hi_iv)
        else:
            # split_neg_halfpi: phi_lo < -pi/2 < phi_hi => cos(phi_lo) <= 0, cos(phi_hi) >= 0
            if is_upper:
                y_lo_iv = interval_scale(rho_lo, c_lo_iv)
                y_hi_iv = interval_scale(rho_hi, c_hi_iv)
            else:
                y_lo_iv = interval_scale(rho_hi, c_lo_iv)
                y_hi_iv = interval_scale(rho_lo, c_hi_iv)
        diff_y = interval_sub(y_hi_iv, y_lo_iv)
        k_iv = (diff_y[0] / width, diff_y[1] / width)
        b_iv = interval_sub(y_lo_iv, interval_scale(phi_lo, k_iv))
        k_q, k_rad = _iv_mid_rad(k_iv)
        b_q, b_rad = _iv_mid_rad(b_iv)
        pad = k_rad * max_abs_phi + b_rad
        if is_upper:
            pad += max(Fraction(0), y_lo_iv[1] - (k_q * phi_lo + b_q + pad), y_hi_iv[1] - (k_q * phi_hi + b_q + pad))
        else:
            pad += max(Fraction(0), (k_q * phi_lo + b_q - pad) - y_lo_iv[0], (k_q * phi_hi + b_q - pad) - y_hi_iv[0])
        return k_q, b_q, pad

    # Standard pos / neg / mixed tangent or secant
    if kind == "tangent":
        p_q = _frac(ln["p_reduced"])
        cp_iv, sp_iv = cos_sin_interval((p_q, p_q))
        k_iv = (-sp_iv[1], -sp_iv[0])
        b_iv = interval_add(cp_iv, interval_scale(p_q, sp_iv))
        k_q, k_rad = _iv_mid_rad(k_iv)
        b_q, b_rad = _iv_mid_rad(b_iv)
        pad = k_rad * max_abs_phi + b_rad
        if is_upper:
            pad += max(Fraction(0), c_lo_iv[1] - (k_q * phi_lo + b_q + pad), c_hi_iv[1] - (k_q * phi_hi + b_q + pad))
        else:
            pad += max(Fraction(0), (k_q * phi_lo + b_q - pad) - c_lo_iv[0], (k_q * phi_hi + b_q - pad) - c_hi_iv[0])
    elif kind == "secant":
        width = phi_hi - phi_lo
        diff_c_iv = interval_sub(c_hi_iv, c_lo_iv)
        k_iv = (diff_c_iv[0] / width, diff_c_iv[1] / width)
        b_iv = interval_sub(c_lo_iv, interval_scale(phi_lo, k_iv))
        k_q, k_rad = _iv_mid_rad(k_iv)
        b_q, b_rad = _iv_mid_rad(b_iv)
        pad = k_rad * max_abs_phi + b_rad
        if is_upper:
            pad += max(Fraction(0), c_lo_iv[1] - (k_q * phi_lo + b_q + pad), c_hi_iv[1] - (k_q * phi_hi + b_q + pad))
        else:
            pad += max(Fraction(0), (k_q * phi_lo + b_q - pad) - c_lo_iv[0], (k_q * phi_hi + b_q - pad) - c_hi_iv[0])
    else:
        raise ValueError(f"Unknown hull line kind: {kind}")

    if eff_region == "pos":
        scale = rho_hi if is_upper else rho_lo
        bias = Fraction(0)
    elif eff_region == "neg":
        scale = rho_lo if is_upper else rho_hi
        bias = Fraction(0)
    else:
        scale = rho_hi
        bias = drho * max(Fraction(0), -c_min_ex) if is_upper else drho * max(Fraction(0), c_max_ex)
    return scale * k_q, scale * b_q, scale * pad + bias


def verify_joint_sll_certificate(
    entry: Dict[str, Any],
    expected_spec: Optional[Dict[str, Any]] = None,
) -> Tuple[bool, Dict[str, Any]]:
    """
    Patch-P0 + TSP-Polish Pure-Fraction Verifier for Correlation-Preserving Joint SLL Certificates:
      0. Validates physical parameter bounds (0 < rho_lo <= rho_hi <= 1, gamma_therm > 0) and optional
         ground-truth expected_spec (sidelobe_uv coverage, gamma_therm, rho_lo/rho_hi).
      1. Enforces mandatory inscribed-circle contraction rho_eff <= rho_SL * cos_lo(pi / K).
      2. Enforces bilateral mutual-coupling + Peano deduction Delta_joint = (1 + rho_eff)*tau_mc + tau_cont.
      3. Proves the exact per-element phasor identity A_n*cos(gamma_n + d) = cos(a_SL + d) - rho_eff*cos(a_0 + d)
         by checking |A_n*cos(gamma_n) - X_n| + |A_n*sin(gamma_n) - Y_n| in Fraction and adding outward error.
      4. Verifies inflection-split lossy annular hulls + EM-U7 exact zero-sum duals <= 0 strictly.
    """
    cfg = entry["config"]
    nx = int(cfg["nx"])
    ny = int(cfg["ny"])
    n = nx * ny
    k_gon = int(entry["k_gon"])
    rho_sl_q = _frac(entry["rho_sl"])
    rho_eff_q = _frac(entry["rho_eff"])
    phi0_q = _frac(entry["phi0_ref"])
    tau_mc_q = _frac(cfg["tau_mc_margin"])
    tau_cont_q = _frac(cfg["tau_cont_margin"])
    rho_lo = _frac(cfg["rho_lo"])
    rho_hi = _frac(cfg["rho_hi"])
    gamma_q = _frac(cfg["gamma_therm"])
    dd_q = [_frac(x) for x in cfg["mode_half_widths"]]
    m_modes = len(dd_q)
    weights_q = [_frac(x) for x in cfg["weights"]]
    modes_q = [[_frac(v) for v in m] for m in cfg["deformation_modes"]]
    subarrays: List[List[int]] = entry["subarrays"]
    n_groups = len(subarrays)

    # 0. Strict physical & specification integrity checks (blocks tamper attacks 3, 4, 6)
    if not (Fraction(0) < rho_lo <= rho_hi <= Fraction(1)):
        return False, {"error": f"Invalid lossy amplitude bounds: rho_lo={float(rho_lo)}, rho_hi={float(rho_hi)}"}
    if gamma_q <= Fraction(0):
        return False, {"error": f"Invalid ellipsoid radius gamma_therm={float(gamma_q)}"}
    if expected_spec is not None:
        if "gamma_therm" in expected_spec and gamma_q < _frac(expected_spec["gamma_therm"]):
            return False, {
                "error": f"Tampered uncertainty ellipsoid: gamma_therm={float(gamma_q)} < required {float(_frac(expected_spec['gamma_therm']))}"
            }
        if "rho_lo" in expected_spec and rho_lo > _frac(expected_spec["rho_lo"]):
            return False, {
                "error": f"Tampered lossy lower bound: rho_lo={float(rho_lo)} > required {float(_frac(expected_spec['rho_lo']))}"
            }
        if "rho_hi" in expected_spec and rho_hi < _frac(expected_spec["rho_hi"]):
            return False, {
                "error": f"Tampered lossy upper bound: rho_hi={float(rho_hi)} < required {float(_frac(expected_spec['rho_hi']))}"
            }
        if "sidelobe_uv" in expected_spec:
            cert_uv = {(_frac(ac["u"]), _frac(ac["v"])) for ac in entry["angle_certificates"]}
            for req_u, req_v in expected_spec["sidelobe_uv"]:
                if (_frac(req_u), _frac(req_v)) not in cert_uv:
                    return False, {"error": f"Missing required angular grid cell ({req_u}, {req_v}) in certificate"}
    if "sidelobe_uv" in cfg:
        cert_uv = {(_frac(ac["u"]), _frac(ac["v"])) for ac in entry["angle_certificates"]}
        for req_u, req_v in cfg["sidelobe_uv"]:
            if (_frac(req_u), _frac(req_v)) not in cert_uv:
                return False, {"error": f"Missing required angular grid cell ({req_u}, {req_v}) in certificate"}

    # 1. Verify mandatory inscribed-circle contraction rho_eff <= rho_SL * cos_lo(pi / K)
    cos_pi_k_iv, _ = cos_sin_interval(interval_scale(Fraction(1, k_gon), (PI_LO, PI_HI)))
    cos_pi_k_lo = cos_pi_k_iv[0]
    if rho_eff_q > rho_sl_q * cos_pi_k_lo:
        return False, {"error": f"Inscribed-circle contraction VIOLATED: rho_eff={float(rho_eff_q)} > rho_sl*cos_lo={float(rho_sl_q*cos_pi_k_lo)}"}

    # 2. Exact bilateral deduction Delta_joint = (1 + rho_eff) * tau_mc + tau_cont
    delta_joint_exact = (Fraction(1) + rho_eff_q) * tau_mc_q + tau_cont_q

    # 3. Exact ellipsoid half-width upper bounds
    h_ellip_hi: List[Fraction] = []
    for i in range(n):
        h_box_i = sum((abs(modes_q[m][i]) * dd_q[m] for m in range(m_modes)), Fraction(0))
        sum_sq = sum(((modes_q[m][i] * dd_q[m]) ** 2 for m in range(m_modes)), Fraction(0))
        _, sq_hi = rational_sqrt_interval(sum_sq, bits=64)
        h_ellip_hi.append(min(h_box_i, gamma_q * sq_hi))

    feed_cache = _precompute_2d_feed_cache(cfg)
    u0_q = _frac(cfg["scan_u0"])
    v0_q = _frac(cfg["scan_v0"])
    theta_0_ivs = _compute_2d_nominal_phase_intervals(cfg, u0_q, v0_q, feed_cache=feed_cache)
    # Precompute cos/sin of (theta_0 - phi0)
    c0_ivs: List[Tuple[Fraction, Fraction]] = []
    s0_ivs: List[Tuple[Fraction, Fraction]] = []
    for i in range(n):
        c_iv, s_iv = cos_sin_interval((theta_0_ivs[i][0] - phi0_q, theta_0_ivs[i][1] - phi0_q))
        c0_ivs.append(c_iv)
        s0_ivs.append(s_iv)

    alpha_ivs = [interval_scale(Fraction(k, k_gon), (TWO_PI_LO, TWO_PI_HI)) for k in range(k_gon)]

    verified_dirs = 0
    verified_zero_sums = 0
    global_max_j = Fraction(-10**9)
    max_phasor_err = Fraction(0)

    for ac in entry["angle_certificates"]:
        u_q = _frac(ac["u"])
        v_q = _frac(ac["v"])
        theta_sl_ivs = _compute_2d_nominal_phase_intervals(cfg, u_q, v_q, feed_cache=feed_cache)

        for d_cert in ac["directions"]:
            k = int(d_cert["k"])
            alpha_iv = alpha_ivs[k]
            mode = d_cert["mode"]

            # Compute exact phasor combination (amp_q, gamma_q) + exact outward error pad
            amp_q: List[Fraction] = []
            gam_q: List[Fraction] = []
            phasor_pad = Fraction(0)
            for i in range(n):
                asl_iv = interval_sub(theta_sl_ivs[i], alpha_iv)
                csl_iv, ssl_iv = cos_sin_interval(asl_iv)
                x_iv = interval_sub(csl_iv, interval_scale(rho_eff_q, c0_ivs[i]))
                y_iv = interval_sub(ssl_iv, interval_scale(rho_eff_q, s0_ivs[i]))
                xm, xr = _iv_mid_rad(x_iv, max_denom=10**14)
                ym, yr = _iv_mid_rad(y_iv, max_denom=10**14)
                # Float guess for A and gamma, then PROVED in Fraction!
                af = math.hypot(float(xm), float(ym))
                gf = math.atan2(float(ym), float(xm))
                aq = Fraction(af).limit_denominator(10**14)
                gq = Fraction(gf).limit_denominator(10**14)
                cg_iv, sg_iv = cos_sin_interval((gq, gq))
                err_x = max(abs(aq * cg_iv[0] - x_iv[0]), abs(aq * cg_iv[1] - x_iv[1]))
                err_y = max(abs(aq * sg_iv[0] - y_iv[0]), abs(aq * sg_iv[1] - y_iv[1]))
                phasor_pad += rho_hi * weights_q[i] * (err_x + err_y)
                amp_q.append(aq)
                gam_q.append(gq)

            if phasor_pad > max_phasor_err:
                max_phasor_err = phasor_pad

            if mode == "interval":
                u_iv = delta_joint_exact + phasor_pad
                for i in range(n):
                    c_m = _cos_interval_max_exact(gam_q[i] - h_ellip_hi[i], gam_q[i] + h_ellip_hi[i])
                    z_m = rho_hi * c_m if c_m >= 0 else rho_lo * c_m
                    u_iv += weights_q[i] * amp_q[i] * z_m
                if u_iv > Fraction(0):
                    return False, {"error": f"Joint SLL interval check FAILED at k={k}: J={float(u_iv)} > 0"}
                if u_iv > global_max_j:
                    global_max_j = u_iv
                verified_dirs += 1
                continue

            # Decomposed LP check with exact zero-sum nu_g
            nu_q = [[_frac(x) for x in row] for row in d_cert["nu_zero_sum"]]
            for m in range(m_modes):
                if sum((nu_q[g][m] for g in range(n_groups)), Fraction(0)) != Fraction(0):
                    return False, {"error": f"Joint SLL zero-sum VIOLATED on mode {m}"}
            verified_zero_sums += 1

            total_j = delta_joint_exact + phasor_pad
            for g in range(n_groups):
                elems_g = subarrays[g]
                n_g = len(elems_g)
                n_vars = m_modes + n_g
                lb_g = [-dd_q[m] for m in range(m_modes)] + [-rho_hi] * n_g
                ub_g = [dd_q[m] for m in range(m_modes)] + [rho_hi] * n_g

                rows: List[Tuple[List[Tuple[int, Fraction]], Fraction]] = []
                for m in range(m_modes):
                    rows.append(([(m, Fraction(1))], dd_q[m]))
                    rows.append(([(m, Fraction(-1))], dd_q[m]))

                for local_i, em in enumerate(d_cert["subarray_hull_meta"][g]):
                    gi = int(em["elem_idx"])
                    z_col = m_modes + local_i
                    pm = int(em["period_m"])
                    region = str(em["region"])

                    shift_iv = interval_scale(Fraction(pm), (TWO_PI_LO, TWO_PI_HI))
                    phi_base_iv = (gam_q[gi] - shift_iv[1], gam_q[gi] - shift_iv[0])
                    phi_lo = phi_base_iv[0] - h_ellip_hi[gi]
                    phi_hi = phi_base_iv[1] + h_ellip_hi[gi]
                    c_lo_iv, _ = cos_sin_interval((phi_lo, phi_lo))
                    c_hi_iv, _ = cos_sin_interval((phi_hi, phi_hi))
                    c_min_ex, c_max_ex = _cos_interval_minmax_exact(phi_lo, phi_hi)

                    eff_region = region
                    if region == "pos" and c_min_ex < 0:
                        eff_region = "mixed"
                    elif region == "neg" and c_max_ex > 0:
                        eff_region = "mixed"

                    for ln in em["lines"]:
                        is_upper = bool(ln["is_upper"])
                        if str(ln["kind"]) == "const":
                            if is_upper:
                                c_m = _cos_interval_max_exact(phi_lo, phi_hi)
                                rows.append(([(z_col, Fraction(1))], rho_hi * c_m if c_m >= 0 else rho_lo * c_m))
                            else:
                                rows.append(([(z_col, Fraction(-1))], rho_hi))
                            continue

                        k_eff, b_eff, pad_eff = _verify_inflection_split_lossy_line(
                            ln, eff_region, phi_lo, phi_hi, c_lo_iv, c_hi_iv, c_min_ex, c_max_ex, rho_lo, rho_hi
                        )
                        k_phi_base_iv = interval_scale(k_eff, phi_base_iv)
                        if is_upper:
                            rhs_val = k_phi_base_iv[1] + b_eff + pad_eff
                            entries = [(z_col, Fraction(1))] + [
                                (m, -k_eff * modes_q[m][gi]) for m in range(m_modes) if modes_q[m][gi] != 0 and k_eff != 0
                            ]
                            rows.append((entries, rhs_val))
                        else:
                            rhs_val = -k_phi_base_iv[0] - b_eff + pad_eff
                            entries = [(z_col, Fraction(-1))] + [
                                (m, k_eff * modes_q[m][gi]) for m in range(m_modes) if modes_q[m][gi] != 0 and k_eff != 0
                            ]
                            rows.append((entries, rhs_val))

                lam_raw = d_cert["subarray_duals"][g]
                if len(lam_raw) != len(rows):
                    return False, {"error": f"Joint SLL dual len mismatch in subarray {g}: {len(lam_raw)} != {len(rows)}"}
                lam_q = [_frac(x) for x in lam_raw]
                if any(x < 0 for x in lam_q):
                    return False, {"error": f"Negative dual in Joint SLL subarray {g}"}

                at_lam = [Fraction(0)] * n_vars
                lam_b = Fraction(0)
                for r_idx, (entries, rhs_val) in enumerate(rows):
                    lv = lam_q[r_idx]
                    if lv == 0:
                        continue
                    lam_b += lv * rhs_val
                    for col, av in entries:
                        at_lam[col] += lv * av

                resid_g = Fraction(0)
                for j in range(n_vars):
                    if j < m_modes:
                        q_j = nu_q[g][j]
                    else:
                        gi = elems_g[j - m_modes]
                        q_j = weights_q[gi] * amp_q[gi]
                    rj = q_j - at_lam[j]
                    resid_g += max(rj * lb_g[j], rj * ub_g[j])
                total_j += lam_b + resid_g

            if total_j > Fraction(0):
                return False, {"error": f"Joint SLL LP check FAILED at ({float(u_q)},{float(v_q)},k={k}): J={float(total_j)} > 0"}
            if total_j > global_max_j:
                global_max_j = total_j
            verified_dirs += 1

    return True, {
        "passed": True,
        "verified_angles": len(entry["angle_certificates"]),
        "verified_directions": verified_dirs,
        "verified_zero_sum_conditions": verified_zero_sums,
        "exact_j_joint_upper": float(global_max_j),
        "max_phasor_pad_err": float(max_phasor_err),
    }


def verify_online_probe_posterior(entry: Dict[str, Any]) -> Tuple[bool, Dict[str, Any]]:
    """
    Independent pure-Fraction verifier for EM-T Stage 5A (Theorem EM-U8) online sparse probe
    posterior deformation box contraction & safe abstention trigger:
      1. Verifies H_dagger @ H_probe == I_M (accounting for exact rational left-inverse residual
         absorbed into the posterior box bound).
      2. Verifies normal regime (sigma_normal): exact Delta_d_post[m] <= Delta_d_crit[m] for all m.
      3. Verifies occluded regime (sigma_occluded): exists m with Delta_d_post[m] > Delta_d_crit[m]
         (confirming SAFE_ABSTENTION is guaranteed to trigger).
    """
    H = [[_frac(v) for v in row] for row in entry["H_probe"]]  # K x M
    H_dag = [[_frac(v) for v in row] for row in entry["H_dagger"]]  # M x K
    sigma_norm = _frac(entry["sigma_normal"])
    sigma_occ = _frac(entry["sigma_occluded"])
    crit = [_frac(x) for x in entry["delta_d_crit"]]
    k_probes = len(H)
    m_modes = len(H_dag)

    # 1. Exact rational check of E = H_dag @ H - I_M
    max_linv_err = Fraction(0)
    prior_rad = Fraction(15, 100)  # 0.150 rad prior box
    linv_pads = [Fraction(0)] * m_modes
    for i in range(m_modes):
        for j in range(m_modes):
            prod = sum((H_dag[i][r] * H[r][j] for r in range(k_probes)), Fraction(0))
            diff = abs(prod - (Fraction(1) if i == j else Fraction(0)))
            if diff > max_linv_err:
                max_linv_err = diff
            linv_pads[i] += diff * prior_rad

    # 2. Exact rational L1 row norms of H_dag + left-inverse residual pad
    row_l1 = [sum((abs(H_dag[i][r]) for r in range(k_probes)), Fraction(0)) for i in range(m_modes)]
    post_norm_exact = [row_l1[i] * sigma_norm + linv_pads[i] for i in range(m_modes)]
    post_occ_exact = [row_l1[i] * sigma_occ - linv_pads[i] for i in range(m_modes)]

    norm_pass = all(post_norm_exact[i] <= crit[i] for i in range(m_modes))
    occ_triggers_abstain = any(post_occ_exact[i] > crit[i] for i in range(m_modes))

    rep_norm = [float(x) for x in entry["reported_normal_post"]]
    max_recheck_err = max(abs(float(post_norm_exact[i]) - rep_norm[i]) for i in range(m_modes))

    passed = norm_pass and occ_triggers_abstain
    return passed, {
        "passed": passed,
        "left_inv_max_err": float(max_linv_err),
        "normal_post_exact_rad": [float(x) for x in post_norm_exact],
        "occluded_post_exact_rad": [float(x) for x in post_occ_exact],
        "delta_d_crit_rad": [float(x) for x in crit],
        "normal_within_crit": norm_pass,
        "occluded_triggers_safe_abstention": occ_triggers_abstain,
        "recheck_abs_err": max_recheck_err,
    }


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_certificates_file(cert_path: Path, log_path: Path) -> bool:
    t0 = time.perf_counter()
    data = json.loads(cert_path.read_text(encoding="utf-8"))
    cert_sha256 = sha256_file(cert_path)

    lines: List[str] = [
        "========================================================================",
        "EM-A INDEPENDENT EXACT RATIONAL VERIFIER (verify_em.py) AUDIT LOG",
        "Pure Python Standard Library (fractions.Fraction, zero float tolerance)",
        "========================================================================",
        f"Certificates file : {cert_path.name}",
        f"Certificates SHA256: {cert_sha256}",
        "",
    ]

    all_ok = True
    for idx, entry in enumerate(data.get("certificates", []), start=1):
        name = entry.get("name", f"entry_{idx}")
        kind = entry.get("status", "UNKNOWN")
        t_e = time.perf_counter()
        if kind == "COLLISION":
            ok, info = verify_collision_witness(entry["config"], entry["witness"])
        elif kind == "SEPARATED":
            ok, info = verify_separated_certificate(entry)
        elif kind == "DDCT_SEPARATED":
            ok, info = verify_ddct_certificate(entry)
        elif kind in ("THEORY_PERFECT_NULL_COLLISION", "THEORY_PERFECT_NULL_SEPARATED"):
            ok, info = verify_theory_perfect_null(entry)
        elif kind == "LOSSY_2D_COLLISION":
            ok, info = verify_2d_lossy_collision(entry)
        elif kind == "LOSSY_2D_DECOMPOSED_SEPARATED":
            ok, info = verify_decomposed_dual_certificate(entry)
        elif kind == "JOINT_SLL_SEPARATED":
            ok, info = verify_joint_sll_certificate(entry)
        elif kind == "ONLINE_PROBE_POSTERIOR":
            ok, info = verify_online_probe_posterior(entry)
        else:
            ok, info = True, {"note": f"Non-terminal status {kind}; nothing to certify."}
        dt = time.perf_counter() - t_e
        all_ok = all_ok and ok
        verdict_str = "PASS" if ok else "FAIL"
        lines.append(f"[{idx}] {name} | claimed={kind} | audit={verdict_str} | time={dt:.3f}s")
        for k, v in info.items():
            lines.append(f"    {k}: {v}")
        lines.append("")

    total_dt = time.perf_counter() - t0
    lines.append("------------------------------------------------------------------------")
    lines.append(f"OVERALL AUDIT STATUS: {'ALL PASS' if all_ok else 'FAILED'} (total_time={total_dt:.3f}s)")
    lines.append("------------------------------------------------------------------------")

    log_text = "\n".join(lines) + "\n"
    log_path.write_text(log_text, encoding="utf-8")
    print(log_text)
    return all_ok


if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("Usage: python verify_em.py <certificates.json> <verify.log>")
        sys.exit(2)
    ok = verify_certificates_file(Path(sys.argv[1]), Path(sys.argv[2]))
    sys.exit(0 if ok else 1)
