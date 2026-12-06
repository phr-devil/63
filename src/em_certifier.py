"""
Complex-domain Re/Im joint LP/MILP collision certifier for 1D linear reflectarrays
under discrete phase quantization (0/1/2/4-bit) and continuous modal surface deformation.

Outputs strict tri-state verdicts:
  - SEPARATED : All deformation branches certified with exact LP dual upper bounds <= tau_poly.
  - COLLISION : Concrete witness (u*, d*) found where |AF_nonlinear(u*, d*)| > tau (J > 0).
  - UNRESOLVED: Branch or LP budget exhausted without closing all branches or finding a witness.
"""

from __future__ import annotations

import heapq
import math
import time
from dataclasses import dataclass, field
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

from em_model import (
    ReflectarrayConfig,
    effective_tau,
    evaluate_array_factor,
    nominal_element_phases,
    phases_from_indices,
    quantize_phases_nearest,
    sll_db_to_threshold,
)
from rotated_hull import HullLine, build_cos_exact_hull_1d


@dataclass
class LPBuildResult:
    """Linear relaxation A x <= b, variable bounds [lb, ub], and metadata for a box."""

    A_ub: np.ndarray
    b_ub: np.ndarray
    lb: np.ndarray
    ub: np.ndarray
    theta: np.ndarray
    delta_mid: np.ndarray
    delta_half: np.ndarray
    include_chord: List[bool]


@dataclass
class BranchCertificate:
    """Dual certificate for one (angle u, deformation sub-box) across all K polygon faces.
    duals[k] is either a list of nonnegative LP duals or None (certified via exact interval pre-screen).
    hull_meta[k] is populated when envelope_mode == "rotated_exact_hull" (None for taylor1 or interval-certified).
    """

    u: Fraction
    box: Tuple[Tuple[Fraction, Fraction], ...]
    duals: List[Optional[List[float]]]  # K entries: LP dual vector or None if interval-certified
    max_dual_bound: float
    envelope_mode: str = "taylor1"
    hull_meta: Optional[List[Optional[List[Dict]]]] = None


@dataclass
class CollisionWitness:
    """Strict nonlinear collision witness with J = |AF(u, d)| - tau > 0."""

    u: Fraction
    d: Tuple[Fraction, ...]
    af_real: float
    af_imag: float
    af_mag: float
    tau: float
    margin_j: float


@dataclass
class CertificationResult:
    """Complete result of complex-domain reflectarray certification."""

    config_name: str
    status: str  # "SEPARATED" | "COLLISION" | "UNRESOLVED"
    n_elements: int
    total_bits: int
    bit_allocation: Tuple[int, ...]
    phase_indices: Tuple[int, ...]
    tau: float
    sll_db_limit: float
    k_gon: int
    worst_j: float  # > 0 for COLLISION, <= 0 for SEPARATED, upper-bound - tau for UNRESOLVED
    lp_calls: int
    branches_explored: int
    branches_certified: int
    unresolved_branches: int
    elapsed_sec: float
    skipped_lps_prescreen: int = 0
    branch_strategy: str = "sensitivity"
    envelope_mode: str = "taylor1"
    witness: Optional[CollisionWitness] = None
    branch_certificates: List[BranchCertificate] = field(default_factory=list)
    notes: str = ""


def polygon_directions(k_gon: int) -> Tuple[np.ndarray, np.ndarray, float]:
    """
    Regular K-gon outer approximation of the complex disk |z| <= tau:
      |z| <= (1 / cos(pi / K)) * max_{k=0..K-1} (Re(z)*cos(alpha_k) + Im(z)*sin(alpha_k))
    """
    angles = 2.0 * math.pi * np.arange(k_gon, dtype=np.float64) / k_gon
    return np.cos(angles), np.sin(angles), math.cos(math.pi / k_gon)


def synthesize_discrete_phases_milp(
    cfg: ReflectarrayConfig,
    k_gon: int = 16,
    min_mainlobe_re: float = 0.75,
    time_limit_sec: float = 10.0,
) -> Tuple[Tuple[int, ...], float, float]:
    """
    Re/Im joint MILP to synthesize optimal discrete quantized phases psi_n in Q(b_n)
    minimizing nominal worst-case sidelobe amplitude over sidelobe_angles_u,
    subject to Re(AF(u0)) >= min_mainlobe_re.
    Returns (phase_indices, milp_sll_bound, elapsed_sec).
    """
    t0 = time.perf_counter()
    n = cfg.n_elements
    levels = [1 << b for b in cfg.bit_allocation]
    offsets = np.cumsum([0] + levels)
    n_bin = int(offsets[-1])
    # Variables: [z_{0,0}, ..., z_{N-1, L_{N-1}-1}, t] where t is peak sidelobe projection
    n_vars = n_bin + 1
    t_idx = n_bin

    c = np.zeros(n_vars, dtype=np.float64)
    c[t_idx] = 1.0

    integrality = np.ones(n_vars, dtype=np.int8)
    integrality[t_idx] = 0

    lb = np.zeros(n_vars, dtype=np.float64)
    ub = np.ones(n_vars, dtype=np.float64)
    ub[t_idx] = 10.0

    # Precompute base phases (without psi_n) at each u
    zero_psi = np.zeros(n, dtype=np.float64)
    w = np.array(cfg.weights, dtype=np.float64)
    cos_a, sin_a, _ = polygon_directions(k_gon)

    rows: List[np.ndarray] = []
    l_bounds: List[float] = []
    u_bounds: List[float] = []

    # 1. One-hot constraints: sum_m z_{n,m} == 1
    for i in range(n):
        row = np.zeros(n_vars, dtype=np.float64)
        row[offsets[i] : offsets[i + 1]] = 1.0
        rows.append(row)
        l_bounds.append(1.0)
        u_bounds.append(1.0)

    # 2. Mainlobe coherent gain constraint at u0: Re(AF(u0)) >= min_mainlobe_re
    theta_u0 = nominal_element_phases(cfg, cfg.scan_u0, zero_psi)
    row_ml = np.zeros(n_vars, dtype=np.float64)
    for i in range(n):
        L = levels[i]
        for m in range(L):
            psi_im = 2.0 * math.pi * m / L
            row_ml[offsets[i] + m] = w[i] * math.cos(theta_u0[i] + psi_im)
    rows.append(row_ml)
    l_bounds.append(min_mainlobe_re)
    u_bounds.append(np.inf)

    # 3. Sidelobe polygon constraints: Re(AF(u))*cos(a_k) + Im(AF(u))*sin(a_k) - t <= 0
    for u in cfg.sidelobe_angles_u:
        theta_u = nominal_element_phases(cfg, u, zero_psi)
        # Precompute cos/sin for each (i, m)
        c_im = np.zeros(n_bin, dtype=np.float64)
        s_im = np.zeros(n_bin, dtype=np.float64)
        for i in range(n):
            L = levels[i]
            for m in range(L):
                ang = theta_u[i] + 2.0 * math.pi * m / L
                c_im[offsets[i] + m] = w[i] * math.cos(ang)
                s_im[offsets[i] + m] = w[i] * math.sin(ang)
        for k in range(k_gon):
            row = np.zeros(n_vars, dtype=np.float64)
            row[:n_bin] = cos_a[k] * c_im + sin_a[k] * s_im
            row[t_idx] = -1.0
            rows.append(row)
            l_bounds.append(-np.inf)
            u_bounds.append(0.0)

    A = np.vstack(rows)
    res = milp(
        c=c,
        integrality=integrality,
        bounds=Bounds(lb, ub),
        constraints=LinearConstraint(A, l_bounds, u_bounds),
        options={"time_limit": time_limit_sec},
    )
    elapsed = time.perf_counter() - t0
    if not res.success or res.x is None:
        # Fallback to nearest-neighbor if MILP infeasible under min_mainlobe_re
        idx, _ = quantize_phases_nearest(cfg)
        return idx, float("inf"), elapsed

    indices: List[int] = []
    for i in range(n):
        seg = res.x[offsets[i] : offsets[i + 1]]
        indices.append(int(np.argmax(seg)))
    return tuple(indices), float(res.fun), elapsed


def interval_prescreen_direction_bound(
    theta: np.ndarray,
    delta_mid: np.ndarray,
    delta_half: np.ndarray,
    weights: np.ndarray,
    alpha_k: float,
) -> float:
    """
    Exact lossless interval upper bound for Re(e^{-j alpha_k} AF(u; d)) = sum_n w_n cos(phi_n - alpha_k)
    over phi_n in [theta_n + delta_mid_n - delta_half_n, theta_n + delta_mid_n + delta_half_n].

    For any interval [lo, hi], max_{t in [lo, hi]} cos(t) = 1.0 iff there exists an integer m
    with lo <= 2*pi*m <= hi; otherwise it equals max(cos(lo), cos(hi)).
    """
    psi_lo = theta + delta_mid - delta_half - alpha_k
    psi_hi = theta + delta_mid + delta_half - alpha_k
    two_pi = 2.0 * math.pi
    contains_peak = np.ceil(psi_lo / two_pi) <= np.floor(psi_hi / two_pi)
    c_max = np.where(contains_peak, 1.0, np.maximum(np.cos(psi_lo), np.cos(psi_hi)))
    return float(np.sum(weights * c_max))


def build_element_envelope(
    envelope_mode: str,
    elem_idx: int,
    n_elements: int,
    m_modes: int,
    n_vars: int,
    Phi: np.ndarray,
    theta_i: float,
    delta_mid_i: float,
    delta_half_i: float,
    alpha_k: float = 0.0,
) -> Tuple[List[np.ndarray], List[float], Any]:
    """
    Pluggable per-element trigonometric relaxation constraint builder.

    Supported modes:
      - "taylor1"           : Taylor-1 coupling (4 rows) + unit-circle arc chord/tangent cuts (3-4 rows)
                              on variables [d_0..d_{M-1}, c_0..c_{N-1}, s_0..s_{N-1}].
      - "rotated_exact_hull": EM-T Stage 2A rotated 1D exact convex/concave hull of z_i = cos(psi_i)
                              on compact variables [d_0..d_{M-1}, z_0..z_{N-1}], where
                              psi_i = theta_i - alpha_k + sum_m Phi[m, i] * d_m.
    """
    if envelope_mode == "rotated_exact_hull":
        rows: List[np.ndarray] = []
        rhs: List[float] = []
        z_idx = m_modes + elem_idx
        psi_base = float(theta_i - alpha_k)
        psi_lo = psi_base + float(delta_mid_i - delta_half_i)
        psi_hi = psi_base + float(delta_mid_i + delta_half_i)
        period_m, hull_lines = build_cos_exact_hull_1d(psi_lo, psi_hi)

        line_meta: List[Dict] = []
        for ln in hull_lines:
            row = np.zeros(n_vars, dtype=np.float64)
            if ln.is_upper:
                # z_i - k * sum_m Phi[m, i] d_m <= k * psi_base + b
                row[z_idx] = 1.0
                if m_modes > 0 and ln.k != 0.0:
                    row[:m_modes] = -ln.k * Phi[:, elem_idx]
                rows.append(row)
                rhs.append(ln.k * psi_base + ln.b)
            else:
                # -z_i + k * sum_m Phi[m, i] d_m <= -k * psi_base - b
                row[z_idx] = -1.0
                if m_modes > 0 and ln.k != 0.0:
                    row[:m_modes] = ln.k * Phi[:, elem_idx]
                rows.append(row)
                rhs.append(-ln.k * psi_base - ln.b)
            line_meta.append(
                {
                    "is_upper": ln.is_upper,
                    "kind": ln.kind,
                    "p_reduced": ln.p_reduced,
                }
            )
        return rows, rhs, {"period_m": period_m, "lines": line_meta}

    if envelope_mode != "taylor1":
        raise ValueError(f"Unsupported envelope_mode: {envelope_mode}")

    rows: List[np.ndarray] = []
    rhs: List[float] = []
    c_idx = m_modes + elem_idx
    s_idx = m_modes + n_elements + elem_idx
    h = float(delta_half_i)
    phi_mid = float(theta_i + delta_mid_i)
    cm = math.cos(phi_mid)
    sm = math.sin(phi_mid)
    rem = 0.5 * h * h

    # Taylor-1 cosine upper & lower
    r1 = np.zeros(n_vars, dtype=np.float64)
    r1[c_idx] = 1.0
    if m_modes > 0:
        r1[:m_modes] = sm * Phi[:, elem_idx]
    rows.append(r1)
    rhs.append(cm + sm * float(delta_mid_i) + rem)

    rows.append(-r1)
    rhs.append(-cm - sm * float(delta_mid_i) + rem)

    # Taylor-1 sine upper & lower
    r3 = np.zeros(n_vars, dtype=np.float64)
    r3[s_idx] = 1.0
    if m_modes > 0:
        r3[:m_modes] = -cm * Phi[:, elem_idx]
    rows.append(r3)
    rhs.append(sm - cm * float(delta_mid_i) + rem)

    rows.append(-r3)
    rhs.append(-sm + cm * float(delta_mid_i) + rem)

    # Unit circle arc chord cut (valid when h <= pi/2)
    has_chord = h <= 0.5 * math.pi - 1e-9
    if has_chord:
        r5 = np.zeros(n_vars, dtype=np.float64)
        r5[c_idx] = -cm
        r5[s_idx] = -sm
        rows.append(r5)
        rhs.append(-math.cos(h))

    # Tangent cuts at mid, lo, hi
    for phi_t in (phi_mid, phi_mid - h, phi_mid + h):
        rt = np.zeros(n_vars, dtype=np.float64)
        rt[c_idx] = math.cos(phi_t)
        rt[s_idx] = math.sin(phi_t)
        rows.append(rt)
        rhs.append(1.0)

    return rows, rhs, has_chord


def build_box_lp_relaxation(
    cfg: ReflectarrayConfig,
    psi: np.ndarray,
    u: float,
    box: Sequence[Tuple[float, float]],
    envelope_mode: str = "taylor1",
) -> LPBuildResult:
    """
    Construct the exact linear relaxation A_ub x <= b_ub for
    x = [d_0..d_{M-1}, c_0..c_{N-1}, s_0..s_{N-1}]
    over deformation box d_m in [d_lo_m, d_hi_m], delegating element-wise
    trigonometric envelopes to build_element_envelope(envelope_mode, ...).
    """
    n = cfg.n_elements
    m_modes = len(cfg.deformation_modes)
    n_vars = m_modes + 2 * n
    Phi = np.array(cfg.deformation_modes, dtype=np.float64) if m_modes > 0 else np.zeros((0, n))
    theta = nominal_element_phases(cfg, u, psi)

    lb = np.empty(n_vars, dtype=np.float64)
    ub = np.empty(n_vars, dtype=np.float64)
    for m in range(m_modes):
        lb[m] = box[m][0]
        ub[m] = box[m][1]
    lb[m_modes:] = -1.0
    ub[m_modes:] = 1.0

    # Exact element-wise deformation intervals [delta_lo, delta_hi]
    delta_lo = np.zeros(n, dtype=np.float64)
    delta_hi = np.zeros(n, dtype=np.float64)
    for m in range(m_modes):
        d_l, d_h = box[m]
        p_m = Phi[m]
        delta_lo += np.minimum(p_m * d_l, p_m * d_h)
        delta_hi += np.maximum(p_m * d_l, p_m * d_h)

    delta_mid = 0.5 * (delta_lo + delta_hi)
    delta_half = 0.5 * (delta_hi - delta_lo)

    rows: List[np.ndarray] = []
    rhs: List[float] = []
    include_chord: List[bool] = []

    # 1. Explicit d_m box constraints (2M rows)
    for m in range(m_modes):
        r_hi = np.zeros(n_vars, dtype=np.float64)
        r_hi[m] = 1.0
        rows.append(r_hi)
        rhs.append(box[m][1])

        r_lo = np.zeros(n_vars, dtype=np.float64)
        r_lo[m] = -1.0
        rows.append(r_lo)
        rhs.append(-box[m][0])

    # 2 & 3. Element-wise pluggable trigonometric envelope constraints
    for i in range(n):
        e_rows, e_rhs, has_chord = build_element_envelope(
            envelope_mode=envelope_mode,
            elem_idx=i,
            n_elements=n,
            m_modes=m_modes,
            n_vars=n_vars,
            Phi=Phi,
            theta_i=float(theta[i]),
            delta_mid_i=float(delta_mid[i]),
            delta_half_i=float(delta_half[i]),
        )
        rows.extend(e_rows)
        rhs.extend(e_rhs)
        include_chord.append(has_chord)

    A_ub = np.vstack(rows)
    b_ub = np.array(rhs, dtype=np.float64)
    return LPBuildResult(
        A_ub=A_ub,
        b_ub=b_ub,
        lb=lb,
        ub=ub,
        theta=theta,
        delta_mid=delta_mid,
        delta_half=delta_half,
        include_chord=include_chord,
    )


def neumaier_shcherbina_bound(
    A_ub: np.ndarray,
    b_ub: np.ndarray,
    lb: np.ndarray,
    ub: np.ndarray,
    q: np.ndarray,
    lam: np.ndarray,
) -> float:
    """
    Compute sound dual upper bound for max q^T x s.t. A_ub x <= b_ub, lb <= x <= ub:
      U = lam^T b_ub + sum_j max(r_j * lb_j, r_j * ub_j),  r = q - A_ub^T lam, lam >= 0.
    """
    lam_pos = np.maximum(0.0, lam)
    r = q - A_ub.T @ lam_pos
    resid = np.sum(np.maximum(r * lb, r * ub))
    return float(lam_pos @ b_ub + resid)


def solve_box_direction_rotated_hull_lp(
    cfg: ReflectarrayConfig,
    theta_u: np.ndarray,
    delta_mid: np.ndarray,
    delta_half: np.ndarray,
    box_f: Sequence[Tuple[float, float]],
    Phi: np.ndarray,
    weights: np.ndarray,
    alpha_k: float,
) -> Tuple[float, np.ndarray, Optional[np.ndarray], List[Dict]]:
    """
    Build and solve the compact (M + N)-variable LP using EM-T Stage 2A rotated 1D exact
    convex/concave hull for z_n = cos(theta_n - alpha_k + sum_m Phi[m,n] d_m).
    Objective: maximize sum_n w_n z_n.
    Returns (ns_dual_upper_bound, dual_lambda >= 0, primal_d_opt, hull_meta_per_element).
    """
    n = cfg.n_elements
    m_modes = len(cfg.deformation_modes)
    n_vars = m_modes + n

    lb = np.empty(n_vars, dtype=np.float64)
    ub = np.empty(n_vars, dtype=np.float64)
    for m in range(m_modes):
        lb[m] = box_f[m][0]
        ub[m] = box_f[m][1]
    lb[m_modes:] = -1.0
    ub[m_modes:] = 1.0

    rows: List[np.ndarray] = []
    rhs: List[float] = []

    # 1. Explicit box constraints on d_m (2M rows)
    for m in range(m_modes):
        r_hi = np.zeros(n_vars, dtype=np.float64)
        r_hi[m] = 1.0
        rows.append(r_hi)
        rhs.append(box_f[m][1])

        r_lo = np.zeros(n_vars, dtype=np.float64)
        r_lo[m] = -1.0
        rows.append(r_lo)
        rhs.append(-box_f[m][0])

    # 2. Per-element exact 1D rotated convex/concave hull
    hull_meta: List[Dict] = []
    for i in range(n):
        e_rows, e_rhs, meta_i = build_element_envelope(
            envelope_mode="rotated_exact_hull",
            elem_idx=i,
            n_elements=n,
            m_modes=m_modes,
            n_vars=n_vars,
            Phi=Phi,
            theta_i=float(theta_u[i]),
            delta_mid_i=float(delta_mid[i]),
            delta_half_i=float(delta_half[i]),
            alpha_k=alpha_k,
        )
        rows.extend(e_rows)
        rhs.extend(e_rhs)
        hull_meta.append(meta_i)

    A_ub = np.vstack(rows)
    b_ub = np.array(rhs, dtype=np.float64)

    q = np.zeros(n_vars, dtype=np.float64)
    q[m_modes:] = weights

    bounds = list(zip(lb.tolist(), ub.tolist()))
    res = linprog(c=-q, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if not res.success or res.ineqlin is None or res.ineqlin.marginals is None:
        lam = np.zeros(A_ub.shape[0], dtype=np.float64)
        u_bound = neumaier_shcherbina_bound(A_ub, b_ub, lb, ub, q, lam)
        return u_bound, lam, None, hull_meta

    lam = np.maximum(0.0, -np.asarray(res.ineqlin.marginals, dtype=np.float64))
    u_bound = neumaier_shcherbina_bound(A_ub, b_ub, lb, ub, q, lam)
    d_opt = res.x[:m_modes].copy() if res.x is not None else None
    return u_bound, lam, d_opt, hull_meta


def solve_box_direction_lp(
    lp_data: LPBuildResult,
    weights: np.ndarray,
    cos_a: float,
    sin_a: float,
    m_modes: int,
) -> Tuple[float, np.ndarray, Optional[np.ndarray]]:
    """
    Maximize q^T x = sum_n w_n (cos_a * c_n + sin_a * s_n) over the LP relaxation.
    Returns (ns_dual_upper_bound, dual_lambda >= 0, primal_d_opt or None).
    """
    n = len(weights)
    q = np.zeros(m_modes + 2 * n, dtype=np.float64)
    q[m_modes : m_modes + n] = weights * cos_a
    q[m_modes + n : m_modes + 2 * n] = weights * sin_a

    bounds = list(zip(lp_data.lb.tolist(), lp_data.ub.tolist()))
    res = linprog(
        c=-q,
        A_ub=lp_data.A_ub,
        b_ub=lp_data.b_ub,
        bounds=bounds,
        method="highs",
    )
    if not res.success or res.ineqlin is None or res.ineqlin.marginals is None:
        # Safe fallback: zero dual gives valid trivial bound
        lam = np.zeros(lp_data.A_ub.shape[0], dtype=np.float64)
        u_bound = neumaier_shcherbina_bound(
            lp_data.A_ub, lp_data.b_ub, lp_data.lb, lp_data.ub, q, lam
        )
        return u_bound, lam, None

    lam = np.maximum(0.0, -np.asarray(res.ineqlin.marginals, dtype=np.float64))
    u_bound = neumaier_shcherbina_bound(
        lp_data.A_ub, lp_data.b_ub, lp_data.lb, lp_data.ub, q, lam
    )
    d_opt = res.x[:m_modes].copy() if res.x is not None else None
    return u_bound, lam, d_opt


def _to_q(x: float) -> Fraction:
    return Fraction(x).limit_denominator(10**9)


def _check_witness(
    cfg: ReflectarrayConfig,
    psi: np.ndarray,
    u_q: Fraction,
    d_q: Sequence[Fraction],
    tau: float,
) -> Optional[CollisionWitness]:
    """Evaluate exact nonlinear AF(u, d); return CollisionWitness if |AF| > tau strictly."""
    af = evaluate_array_factor(cfg, float(u_q), [float(v) for v in d_q], psi=psi)
    mag = abs(af)
    if mag > tau:
        return CollisionWitness(
            u=u_q,
            d=tuple(d_q),
            af_real=float(af.real),
            af_imag=float(af.imag),
            af_mag=float(mag),
            tau=float(tau),
            margin_j=float(mag - tau),
        )
    return None


def _box_corners_and_center(box: Sequence[Tuple[Fraction, Fraction]]) -> List[Tuple[Fraction, ...]]:
    """Generate center and all vertices (up to 2^M for M<=4) of an exact rational deformation box."""
    m = len(box)
    center = tuple((lo + hi) / 2 for lo, hi in box)
    pts = [center]
    if m <= 4:
        for mask in range(1 << m):
            pt = tuple(box[j][1] if (mask & (1 << j)) else box[j][0] for j in range(m))
            pts.append(pt)
    return pts


def certify_reflectarray(
    cfg: ReflectarrayConfig,
    k_gon: int = 32,
    max_branches_per_angle: int = 128,
    max_total_lps: int = 100000,
    dual_safety_margin: float = 1e-9,
    enable_interval_prescreen: bool = True,
    branch_strategy: str = "sensitivity",
    envelope_mode: str = "taylor1",
) -> CertificationResult:
    """
    Certify a 1D reflectarray over all sidelobe angles and deformation box.
    - Returns COLLISION immediately upon finding a strict nonlinear witness (|AF| > tau_eff).
    - Returns SEPARATED iff ALL angles and ALL branches are certified with exact interval/LP dual bounds <= tau_poly - dual_safety_margin.
    - Otherwise returns UNRESOLVED (never masks unresolved branches as separated or collision).

    Lossless Stage 2 optimizations:
      - enable_interval_prescreen: skip HiGHS LP whenever exact interval bound <= tau_poly - dual_safety_margin.
      - branch_strategy: "sensitivity" splits argmax_m (d_hi_m - d_lo_m) * sum_n w_n |Phi_{n,m}|;
                         "width" splits widest mode dimension (Stage 1 baseline).
    """
    t0 = time.perf_counter()
    if cfg.phase_indices is not None:
        phase_indices = tuple(cfg.phase_indices)
        psi = phases_from_indices(cfg.bit_allocation, phase_indices)
    else:
        phase_indices, psi = quantize_phases_nearest(cfg)

    tau = effective_tau(cfg)
    cos_a, sin_a, cos_pi_k = polygon_directions(k_gon)
    angles_k = 2.0 * math.pi * np.arange(k_gon, dtype=np.float64) / k_gon
    tau_poly = tau * cos_pi_k
    weights = np.array(cfg.weights, dtype=np.float64)
    m_modes = len(cfg.deformation_modes)
    Phi = np.array(cfg.deformation_modes, dtype=np.float64) if m_modes > 0 else np.zeros((0, cfg.n_elements))
    mode_sens_weights = [float(np.sum(weights * np.abs(Phi[m]))) for m in range(m_modes)]
    root_box: Tuple[Tuple[Fraction, Fraction], ...] = tuple(
        (_to_q(lo), _to_q(hi)) for lo, hi in cfg.mode_bounds
    )
    angles_q = [_to_q(u) for u in cfg.sidelobe_angles_u]

    # Phase 1: Fast exact primal witness probe at root center & vertices across all sidelobe angles
    best_witness: Optional[CollisionWitness] = None
    for u_q in angles_q:
        for d_pt in _box_corners_and_center(root_box):
            w_cand = _check_witness(cfg, psi, u_q, d_pt, tau)
            if w_cand is not None:
                if best_witness is None or w_cand.margin_j > best_witness.margin_j:
                    best_witness = w_cand

    if best_witness is not None:
        return CertificationResult(
            config_name=cfg.name,
            status="COLLISION",
            n_elements=cfg.n_elements,
            total_bits=int(sum(cfg.bit_allocation)),
            bit_allocation=cfg.bit_allocation,
            phase_indices=phase_indices,
            tau=tau,
            sll_db_limit=cfg.sll_db_limit,
            k_gon=k_gon,
            worst_j=best_witness.margin_j,
            lp_calls=0,
            branches_explored=0,
            branches_certified=0,
            unresolved_branches=0,
            elapsed_sec=time.perf_counter() - t0,
            skipped_lps_prescreen=0,
            branch_strategy=branch_strategy,
            envelope_mode=envelope_mode,
            witness=best_witness,
            notes="Strict collision witness found on initial box vertex/center probe.",
        )

    # Phase 2: Branch-and-Bound with lossless interval pre-screening + exact Re/Im joint LP dual certificates
    lp_calls = 0
    skipped_lps = 0
    branches_explored = 0
    branches_certified = 0
    unresolved_branches = 0
    all_certs: List[BranchCertificate] = []
    worst_upper_over_cos = -float("inf")
    worst_unresolved_over_cos = -float("inf")

    for u_q in angles_q:
        u_f = float(u_q)
        pq: List[Tuple[float, int, Tuple[Tuple[Fraction, Fraction], ...]]] = []
        tie = 0
        heapq.heappush(pq, (-float("inf"), tie, root_box))
        angle_branches = 0

        while pq:
            if angle_branches >= max_branches_per_angle or lp_calls >= max_total_lps:
                unresolved_branches += len(pq)
                for neg_ub, _, _ in pq:
                    ub_val = -neg_ub
                    if math.isfinite(ub_val):
                        eff = ub_val / cos_pi_k
                        if eff > worst_unresolved_over_cos:
                            worst_unresolved_over_cos = eff
                break

            _, _, box_q = heapq.heappop(pq)
            angle_branches += 1
            branches_explored += 1

            box_f = tuple((float(lo), float(hi)) for lo, hi in box_q)
            lp_data: Optional[LPBuildResult] = None
            theta_u = nominal_element_phases(cfg, u_f, psi)
            # Compute element-wise deformation intervals once for interval pre-screening
            delta_lo = np.zeros(cfg.n_elements, dtype=np.float64)
            delta_hi = np.zeros(cfg.n_elements, dtype=np.float64)
            for m in range(m_modes):
                d_l, d_h = box_f[m]
                p_m = Phi[m]
                delta_lo += np.minimum(p_m * d_l, p_m * d_h)
                delta_hi += np.maximum(p_m * d_l, p_m * d_h)
            delta_mid = 0.5 * (delta_lo + delta_hi)
            delta_half = 0.5 * (delta_hi - delta_lo)

            duals_k: List[Optional[List[float]]] = []
            hull_meta_k: List[Optional[List[Dict]]] = []
            max_ub = -float("inf")
            witness_found: Optional[CollisionWitness] = None

            for k in range(k_gon):
                if enable_interval_prescreen:
                    iv_bound = interval_prescreen_direction_bound(
                        theta_u, delta_mid, delta_half, weights, float(angles_k[k])
                    )
                    if iv_bound <= tau_poly - dual_safety_margin:
                        skipped_lps += 1
                        duals_k.append(None)
                        hull_meta_k.append(None)
                        if iv_bound > max_ub:
                            max_ub = iv_bound
                        continue

                lp_calls += 1
                if envelope_mode == "rotated_exact_hull":
                    u_bound, lam, d_opt, h_meta = solve_box_direction_rotated_hull_lp(
                        cfg=cfg,
                        theta_u=theta_u,
                        delta_mid=delta_mid,
                        delta_half=delta_half,
                        box_f=box_f,
                        Phi=Phi,
                        weights=weights,
                        alpha_k=float(angles_k[k]),
                    )
                    duals_k.append(lam.tolist())
                    hull_meta_k.append(h_meta)
                else:
                    if lp_data is None:
                        lp_data = build_box_lp_relaxation(
                            cfg, psi, u_f, box_f, envelope_mode=envelope_mode
                        )
                    u_bound, lam, d_opt = solve_box_direction_lp(
                        lp_data, weights, float(cos_a[k]), float(sin_a[k]), m_modes
                    )
                    duals_k.append(lam.tolist())
                    hull_meta_k.append(None)

                if u_bound > max_ub:
                    max_ub = u_bound

                # If relaxation exceeds threshold, probe LP primal optimum in exact nonlinear model
                if u_bound > tau_poly - dual_safety_margin and d_opt is not None:
                    d_opt_q = tuple(
                        max(root_box[m][0], min(root_box[m][1], Fraction(float(d_opt[m])).limit_denominator(10**9)))
                        for m in range(m_modes)
                    )
                    w_cand = _check_witness(cfg, psi, u_q, d_opt_q, tau)
                    if w_cand is not None:
                        witness_found = w_cand
                        break

            if witness_found is not None:
                return CertificationResult(
                    config_name=cfg.name,
                    status="COLLISION",
                    n_elements=cfg.n_elements,
                    total_bits=int(sum(cfg.bit_allocation)),
                    bit_allocation=cfg.bit_allocation,
                    phase_indices=phase_indices,
                    tau=tau,
                    sll_db_limit=cfg.sll_db_limit,
                    k_gon=k_gon,
                    worst_j=witness_found.margin_j,
                    lp_calls=lp_calls,
                    branches_explored=branches_explored,
                    branches_certified=branches_certified,
                    unresolved_branches=0,
                    elapsed_sec=time.perf_counter() - t0,
                    skipped_lps_prescreen=skipped_lps,
                    branch_strategy=branch_strategy,
                    envelope_mode=envelope_mode,
                    witness=witness_found,
                    notes="Strict collision witness found via LP relaxation primal optimum.",
                )

            if max_ub <= tau_poly - dual_safety_margin:
                branches_certified += 1
                all_certs.append(
                    BranchCertificate(
                        u=u_q,
                        box=box_q,
                        duals=duals_k,
                        max_dual_bound=float(max_ub),
                        envelope_mode=envelope_mode,
                        hull_meta=hull_meta_k if envelope_mode == "rotated_exact_hull" else None,
                    )
                )
                eff_mag = max_ub / cos_pi_k
                if eff_mag > worst_upper_over_cos:
                    worst_upper_over_cos = eff_mag
            else:
                if m_modes == 0:
                    unresolved_branches += 1
                    eff_mag = max_ub / cos_pi_k
                    if eff_mag > worst_unresolved_over_cos:
                        worst_unresolved_over_cos = eff_mag
                    break
                widths = [hi - lo for lo, hi in box_q]
                if branch_strategy == "sensitivity":
                    scores = [float(widths[m]) * mode_sens_weights[m] for m in range(m_modes)]
                    split_dim = max(range(m_modes), key=lambda idx: scores[idx])
                elif branch_strategy == "width":
                    split_dim = max(range(m_modes), key=lambda idx: widths[idx])
                else:
                    raise ValueError(f"Unknown branch_strategy: {branch_strategy}")

                if float(widths[split_dim]) <= 1e-12:
                    unresolved_branches += 1
                    eff_mag = max_ub / cos_pi_k
                    if eff_mag > worst_unresolved_over_cos:
                        worst_unresolved_over_cos = eff_mag
                    continue
                mid = (box_q[split_dim][0] + box_q[split_dim][1]) / 2
                left = list(box_q)
                right = list(box_q)
                left[split_dim] = (box_q[split_dim][0], mid)
                right[split_dim] = (mid, box_q[split_dim][1])
                for child_box in (tuple(left), tuple(right)):
                    c_pt = tuple((lo + hi) / 2 for lo, hi in child_box)
                    w_cand = _check_witness(cfg, psi, u_q, c_pt, tau)
                    if w_cand is not None:
                        return CertificationResult(
                            config_name=cfg.name,
                            status="COLLISION",
                            n_elements=cfg.n_elements,
                            total_bits=int(sum(cfg.bit_allocation)),
                            bit_allocation=cfg.bit_allocation,
                            phase_indices=phase_indices,
                            tau=tau,
                            sll_db_limit=cfg.sll_db_limit,
                            k_gon=k_gon,
                            worst_j=w_cand.margin_j,
                            lp_calls=lp_calls,
                            branches_explored=branches_explored,
                            branches_certified=branches_certified,
                            unresolved_branches=0,
                            elapsed_sec=time.perf_counter() - t0,
                            skipped_lps_prescreen=skipped_lps,
                            branch_strategy=branch_strategy,
                            envelope_mode=envelope_mode,
                            witness=w_cand,
                            notes="Strict collision witness found on child branch midpoint.",
                        )
                    tie += 1
                    heapq.heappush(pq, (-max_ub, tie, child_box))

    status = "SEPARATED" if unresolved_branches == 0 else "UNRESOLVED"
    if status == "SEPARATED":
        worst_j = worst_upper_over_cos - tau if worst_upper_over_cos > -float("inf") else 0.0
    else:
        worst_j = (
            worst_unresolved_over_cos - tau
            if worst_unresolved_over_cos > -float("inf")
            else worst_upper_over_cos - tau
        )
    return CertificationResult(
        config_name=cfg.name,
        status=status,
        n_elements=cfg.n_elements,
        total_bits=int(sum(cfg.bit_allocation)),
        bit_allocation=cfg.bit_allocation,
        phase_indices=phase_indices,
        tau=tau,
        sll_db_limit=cfg.sll_db_limit,
        k_gon=k_gon,
        worst_j=float(worst_j),
        lp_calls=lp_calls,
        branches_explored=branches_explored,
        branches_certified=branches_certified,
        unresolved_branches=unresolved_branches,
        elapsed_sec=time.perf_counter() - t0,
        skipped_lps_prescreen=skipped_lps,
        branch_strategy=branch_strategy,
        envelope_mode=envelope_mode,
        witness=None,
        branch_certificates=all_certs if status == "SEPARATED" else [],
        notes=(
            f"All angles and branches certified SEPARATED (skipped_lps_prescreen={skipped_lps})."
            if status == "SEPARATED"
            else f"Budget exhausted with {unresolved_branches} unresolved branch(es) (skipped_lps_prescreen={skipped_lps})."
        ),
    )
