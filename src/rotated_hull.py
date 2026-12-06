"""
EM-T Stage 2A Rotated 1D Exact Convex/Concave Hull for z = cos(psi) on [psi_lo, psi_hi].

Provides both:
  1. Fast float64 exact hull generator (used by em_certifier.py to build compact (M+N)-var LPs).
  2. Exact case classification & bisected tangent points (exported in certificates so verify_em.py
     reconstructs and verifies every inequality with provably sound outward Fraction rounding).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import List, Optional, Tuple


@dataclass(frozen=True)
class HullLine:
    """Linear inequality on original unreduced psi:
      is_upper=True  => z <= k * psi + b
      is_upper=False => z >= k * psi + b
    """

    k: float
    b: float
    is_upper: bool
    kind: str  # "tangent" | "secant" | "const"
    p_reduced: Optional[float] = None  # tangent point in reduced coordinates phi = psi - 2*pi*m


def _tangent_line_reduced(p: float) -> Tuple[float, float]:
    """k_tan(p) = -sin(p), b_tan_tilde(p) = cos(p) + p * sin(p)."""
    sp = math.sin(p)
    cp = math.cos(p)
    return -sp, cp + p * sp


def _secant_line_reduced(phi_lo: float, phi_hi: float) -> Tuple[float, float]:
    """k_sec = (cos(hi) - cos(lo)) / (hi - lo), b_sec_tilde = cos(lo) - k_sec * lo."""
    clo = math.cos(phi_lo)
    chi = math.cos(phi_hi)
    k = (chi - clo) / (phi_hi - phi_lo)
    b_tilde = clo - k * phi_lo
    return k, b_tilde


def _bisect_gu(phi_lo: float, phi_hi: float, tol: float = 1e-13) -> float:
    """
    Find unique root p_u* in (phi_lo, pi/2) of:
      g_u(p) = cos(p) - cos(phi_hi) + sin(p) * (p - phi_hi) = 0.
    Returns a conservative point slightly left of the root so g_u(p) >= 0 strictly.
    """
    a = phi_lo
    b = 0.5 * math.pi
    for _ in range(80):
        mid = 0.5 * (a + b)
        val = math.cos(mid) - math.cos(phi_hi) + math.sin(mid) * (mid - phi_hi)
        if val > 0.0:
            a = mid
        else:
            b = mid
        if b - a <= tol:
            break
    # Return left endpoint `a` where g_u(a) >= 0 strictly (guarantees tangent lies above cos(phi_hi))
    return a


def _bisect_gl(phi_lo: float, phi_hi: float, tol: float = 1e-13) -> float:
    """
    Find unique root p_l* in (pi/2, phi_hi) of:
      g_l(p) = cos(p) - cos(phi_lo) + sin(p) * (p - phi_lo) = 0.
    Returns a conservative point slightly right of the root so g_l(p) <= 0 strictly.
    """
    a = 0.5 * math.pi
    b = phi_hi
    for _ in range(80):
        mid = 0.5 * (a + b)
        val = math.cos(mid) - math.cos(phi_lo) + math.sin(mid) * (mid - phi_lo)
        if val > 0.0:
            a = mid
        else:
            b = mid
        if b - a <= tol:
            break
    # Return right endpoint `b` where g_l(b) <= 0 strictly (guarantees tangent lies below cos(phi_lo))
    return b


def build_cos_exact_hull_1d(psi_lo: float, psi_hi: float) -> Tuple[int, List[HullLine]]:
    """
    Construct the EM-T Stage 2A exact 1D convex/concave hull of z = cos(psi) on [psi_lo, psi_hi].
    Requires psi_hi - psi_lo <= pi (falls back safely to [-1, 1] box if wider than pi).

    Returns (period_m, list_of_HullLine) where psi = phi + 2*pi*m.
    """
    psi_c = 0.5 * (psi_lo + psi_hi)
    two_pi = 2.0 * math.pi
    half_pi = 0.5 * math.pi
    m = int(round(psi_c / two_pi))
    phi_lo = psi_lo - two_pi * m
    phi_hi = psi_hi - two_pi * m
    phi_c = psi_c - two_pi * m
    width = phi_hi - phi_lo

    lines: List[HullLine] = []

    if width <= 1e-13:
        c0 = math.cos(phi_c)
        lines.append(HullLine(k=0.0, b=c0, is_upper=True, kind="const"))
        lines.append(HullLine(k=0.0, b=c0, is_upper=False, kind="const"))
        return m, lines

    if width > math.pi + 1e-12:
        # Sound fallback when interval width exceeds pi
        lines.append(HullLine(k=0.0, b=1.0, is_upper=True, kind="const"))
        lines.append(HullLine(k=0.0, b=-1.0, is_upper=False, kind="const"))
        return m, lines

    def add_tan(p: float, is_upper: bool) -> None:
        k, b_tilde = _tangent_line_reduced(p)
        lines.append(HullLine(k=k, b=b_tilde - two_pi * m * k, is_upper=is_upper, kind="tangent", p_reduced=p))

    def add_sec(is_upper: bool) -> None:
        k, b_tilde = _secant_line_reduced(phi_lo, phi_hi)
        lines.append(HullLine(k=k, b=b_tilde - two_pi * m * k, is_upper=is_upper, kind="secant"))

    # Case 1: phi_lo >= -pi/2 and phi_hi <= pi/2 (strictly concave)
    if phi_lo >= -half_pi - 1e-12 and phi_hi <= half_pi + 1e-12:
        for p in (phi_lo, phi_c, phi_hi):
            add_tan(p, is_upper=True)
        add_sec(is_upper=False)
        return m, lines

    # Case 2: phi_lo >= pi/2 or phi_hi <= -pi/2 (strictly convex)
    if phi_lo >= half_pi - 1e-12 or phi_hi <= -half_pi + 1e-12:
        add_sec(is_upper=True)
        for p in (phi_lo, phi_c, phi_hi):
            add_tan(p, is_upper=False)
        return m, lines

    # Case 3: phi_lo < pi/2 < phi_hi (inflection at +pi/2)
    if phi_lo < half_pi < phi_hi:
        # Upper hull
        gu_lo = math.cos(phi_lo) - math.cos(phi_hi) + math.sin(phi_lo) * (phi_lo - phi_hi)
        if gu_lo > 1e-12:
            p_u = _bisect_gu(phi_lo, phi_hi)
            add_tan(phi_lo, is_upper=True)
            add_tan(p_u, is_upper=True)
            if p_u - phi_lo > 1e-6:
                add_tan(0.5 * (phi_lo + p_u), is_upper=True)
        else:
            add_sec(is_upper=True)

        # Lower hull
        gl_hi = math.cos(phi_hi) - math.cos(phi_lo) + math.sin(phi_hi) * (phi_hi - phi_lo)
        if gl_hi < -1e-12:
            p_l = _bisect_gl(phi_lo, phi_hi)
            add_tan(phi_hi, is_upper=False)
            add_tan(p_l, is_upper=False)
        else:
            add_sec(is_upper=False)
        return m, lines

    # Case 4: phi_lo < -pi/2 < phi_hi (inflection at -pi/2) -> mirror to [-phi_hi, -phi_lo]
    if phi_lo < -half_pi < phi_hi:
        m_lo = -phi_hi
        m_hi = -phi_lo

        # Upper hull via mirrored Case 3
        gu_lo = math.cos(m_lo) - math.cos(m_hi) + math.sin(m_lo) * (m_lo - m_hi)
        if gu_lo > 1e-12:
            p_u_tilde = _bisect_gu(m_lo, m_hi)
            p_u = -p_u_tilde
            add_tan(phi_hi, is_upper=True)
            add_tan(p_u, is_upper=True)
            if phi_hi - p_u > 1e-6:
                add_tan(0.5 * (phi_hi + p_u), is_upper=True)
        else:
            add_sec(is_upper=True)

        # Lower hull via mirrored Case 3
        gl_hi = math.cos(m_hi) - math.cos(m_lo) + math.sin(m_hi) * (m_hi - m_lo)
        if gl_hi < -1e-12:
            p_l_tilde = _bisect_gl(m_lo, m_hi)
            p_l = -p_l_tilde
            add_tan(phi_lo, is_upper=False)
            add_tan(p_l, is_upper=False)
        else:
            add_sec(is_upper=False)
        return m, lines

    # Fallback (should never trigger for width <= pi)
    lines.append(HullLine(k=0.0, b=1.0, is_upper=True, kind="const"))
    lines.append(HullLine(k=0.0, b=-1.0, is_upper=False, kind="const"))
    return m, lines
