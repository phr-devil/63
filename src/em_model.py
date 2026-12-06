"""
Core physical model for 1D linear reconfigurable reflectarray (RIS/Reflectarray)
with discrete phase quantization (0/1/2/4-bit) and modal surface deformation.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np


@dataclass(frozen=True)
class ReflectarrayConfig:
    """Configuration of a 1D linear reflectarray with heterogeneous quantization."""

    name: str
    n_elements: int
    bit_allocation: Tuple[int, ...]
    weights: Tuple[float, ...]
    scan_u0: float
    focal_ratio: float  # F/D ratio for spherical feed illumination; 0.0 means plane-wave feed
    element_spacing_wl: float = 0.5  # in wavelengths (0.5 => kd = pi)
    phase_indices: Optional[Tuple[int, ...]] = None  # discrete codebook indices; None => nearest-neighbor
    sll_db_limit: float = -13.0  # worst-case sidelobe level limit relative to ideal mainlobe (dB)
    tau_cont_margin: float = 0.0  # Lipschitz/Peano margin deduction for continuous sidelobe angular certification
    continuous_angle_cert: bool = False  # if True, auto-computes tau_cont_margin from sidelobe grid step delta_u
    delta_u_step: float = 0.0  # uniform sidelobe sampling step Delta_u for continuous-angle certification
    sidelobe_angles_u: Tuple[float, ...] = ()
    deformation_modes: Tuple[Tuple[float, ...], ...] = ()  # shape (M, N)
    mode_bounds: Tuple[Tuple[float, float], ...] = ()  # shape (M, 2): (d_lo, d_hi) in radians

    def __post_init__(self) -> None:
        if len(self.bit_allocation) != self.n_elements:
            raise ValueError("bit_allocation length must match n_elements")
        if len(self.weights) != self.n_elements:
            raise ValueError("weights length must match n_elements")
        if len(self.deformation_modes) != len(self.mode_bounds):
            raise ValueError("deformation_modes and mode_bounds length mismatch")
        if self.tau_cont_margin < 0.0:
            raise ValueError("tau_cont_margin must be non-negative")
        if self.delta_u_step < 0.0:
            raise ValueError("delta_u_step must be non-negative")
        for m_vec in self.deformation_modes:
            if len(m_vec) != self.n_elements:
                raise ValueError("Each deformation mode vector must have length n_elements")


def element_positions_wl(n_elements: int, spacing_wl: float = 0.5) -> np.ndarray:
    """Centered element positions in wavelengths: x_n = (n - (N-1)/2) * spacing_wl."""
    idx = np.arange(n_elements, dtype=np.float64)
    return (idx - 0.5 * (n_elements - 1)) * spacing_wl


def feed_taper_weights(
    n_elements: int,
    focal_ratio: float = 0.75,
    feed_q: float = 6.0,
    spacing_wl: float = 0.5,
) -> Tuple[float, ...]:
    """
    Standard reflectarray horn-feed illumination amplitude taper:
      w_n proportional to cos^q(theta_f,n) / r_n
    Normalized so sum(w_n) = 1.0 (ideal broadside/steered coherent gain = 1.0).
    """
    x = element_positions_wl(n_elements, spacing_wl)
    aperture = n_elements * spacing_wl
    focal_len = focal_ratio * aperture
    r = np.sqrt(focal_len**2 + x**2)
    cos_tf = focal_len / r
    raw = (cos_tf**feed_q) * (focal_len / r)
    weights = raw / np.sum(raw)
    # Round to clean rational-friendly decimals (exact 1e-6 precision) and renormalize
    w_q = [round(float(w), 6) for w in weights]
    s = sum(w_q)
    w_norm = [w / s for w in w_q]
    return tuple(w_norm)


def feed_phase_rad(
    n_elements: int,
    focal_ratio: float = 0.75,
    spacing_wl: float = 0.5,
) -> np.ndarray:
    """Spherical-wave feed illumination phase at each element: -2*pi*(r_n - F)."""
    if focal_ratio <= 0.0:
        return np.zeros(n_elements, dtype=np.float64)
    x = element_positions_wl(n_elements, spacing_wl)
    aperture = n_elements * spacing_wl
    focal_len = focal_ratio * aperture
    r = np.sqrt(focal_len**2 + x**2)
    return -2.0 * math.pi * (r - focal_len)


def ideal_steering_phases(cfg: ReflectarrayConfig) -> np.ndarray:
    """
    Ideal continuous compensation phase psi_n^ideal such that at u = scan_u0,
    2*pi*x_n*u0 + phi_feed_n + psi_n^ideal = 0 (mod 2*pi).
    """
    x = element_positions_wl(cfg.n_elements, cfg.element_spacing_wl)
    phi_feed = feed_phase_rad(cfg.n_elements, cfg.focal_ratio, cfg.element_spacing_wl)
    return -(2.0 * math.pi * x * cfg.scan_u0 + phi_feed)


def quantize_phases_nearest(cfg: ReflectarrayConfig) -> Tuple[Tuple[int, ...], np.ndarray]:
    """
    Nearest-neighbor discrete phase quantization for each element's bit budget b_n.
    For b_n == 0: 1 state (index 0, phase 0.0).
    For b_n >= 1: 2^{b_n} uniform states m * 2*pi / 2^{b_n}.
    """
    ideal = ideal_steering_phases(cfg)
    indices: List[int] = []
    phases = np.zeros(cfg.n_elements, dtype=np.float64)
    for n, b in enumerate(cfg.bit_allocation):
        levels = 1 << b
        if levels == 1:
            idx = 0
        else:
            step = 2.0 * math.pi / levels
            idx = int(round((ideal[n] % (2.0 * math.pi)) / step)) % levels
        indices.append(idx)
        phases[n] = idx * (2.0 * math.pi / levels)
    return tuple(indices), phases


def phases_from_indices(bit_allocation: Sequence[int], indices: Sequence[int]) -> np.ndarray:
    """Convert discrete phase state indices to phases in radians."""
    phases = np.zeros(len(bit_allocation), dtype=np.float64)
    for n, (b, idx) in enumerate(zip(bit_allocation, indices)):
        levels = 1 << b
        phases[n] = (int(idx) % levels) * (2.0 * math.pi / levels)
    return phases


def build_ripple_modes(n_elements: int, n_modes: int = 2) -> Tuple[Tuple[float, ...], ...]:
    """
    Construct normalized physical surface deformation modes (e.g. structural bending & ripple):
      Mode 0: quadratic thermal/gravity bow: (2*x/L)^2 - 1/3  (normalized to max |phi| = 1)
      Mode 1: asymmetric S-ripple: sin(pi * (2*x/L))          (normalized to max |phi| = 1)
      Mode 2: higher-order W-ripple: cos(2*pi * (2*x/L))      (normalized to max |phi| = 1)
    """
    xi = np.linspace(-1.0, 1.0, n_elements)
    modes: List[Tuple[float, ...]] = []
    if n_modes >= 1:
        m0 = xi**2 - np.mean(xi**2)
        m0 = m0 / np.max(np.abs(m0))
        modes.append(tuple(round(float(v), 6) for v in m0))
    if n_modes >= 2:
        m1 = np.sin(math.pi * xi)
        m1 = m1 / np.max(np.abs(m1))
        modes.append(tuple(round(float(v), 6) for v in m1))
    if n_modes >= 3:
        m2 = np.cos(2.0 * math.pi * xi)
        m2 = m2 / np.max(np.abs(m2))
        modes.append(tuple(round(float(v), 6) for v in m2))
    return tuple(modes)


def default_sidelobe_grid(
    n_elements: int,
    scan_u0: float,
    spacing_wl: float = 0.5,
    n_points: int = 41,
    guard_bw_factor: float = 2.0,
) -> Tuple[float, ...]:
    """
    Build sidelobe observation grid u = sin(theta) in [-0.95, 0.95] excluding
    the mainlobe region |u - scan_u0| < guard_bw_factor / (N * spacing_wl).
    """
    half_null = guard_bw_factor / (n_elements * spacing_wl)
    grid = np.linspace(-0.95, 0.95, n_points)
    sl = [round(float(u), 6) for u in grid if abs(float(u) - scan_u0) >= half_null]
    return tuple(sl)


def nominal_element_phases(cfg: ReflectarrayConfig, u: float, psi: np.ndarray) -> np.ndarray:
    """Nominal total phase theta_n(u) = 2*pi*x_n*u + phi_feed_n + psi_n."""
    x = element_positions_wl(cfg.n_elements, cfg.element_spacing_wl)
    phi_feed = feed_phase_rad(cfg.n_elements, cfg.focal_ratio, cfg.element_spacing_wl)
    return 2.0 * math.pi * x * u + phi_feed + psi


def evaluate_array_factor(
    cfg: ReflectarrayConfig,
    u: float,
    d: Sequence[float],
    psi: Optional[np.ndarray] = None,
) -> complex:
    """Evaluate exact nonlinear complex array factor AF(u; psi, delta(d))."""
    if psi is None:
        if cfg.phase_indices is not None:
            psi = phases_from_indices(cfg.bit_allocation, cfg.phase_indices)
        else:
            _, psi = quantize_phases_nearest(cfg)
    theta = nominal_element_phases(cfg, u, psi)
    Phi = np.array(cfg.deformation_modes, dtype=np.float64)  # (M, N)
    d_arr = np.array(d, dtype=np.float64)
    delta = d_arr @ Phi if Phi.size > 0 else np.zeros(cfg.n_elements, dtype=np.float64)
    total_phase = theta + delta
    w = np.array(cfg.weights, dtype=np.float64)
    re = float(np.sum(w * np.cos(total_phase)))
    im = float(np.sum(w * np.sin(total_phase)))
    return complex(re, im)


def uniform_sidelobe_grid(
    n_elements: int,
    scan_u0: float,
    delta_u: float = 0.02,
    spacing_wl: float = 0.5,
    u_max: float = 0.96,
    guard_bw_factor: float = 2.0,
) -> Tuple[float, ...]:
    """
    Build a strictly uniform sidelobe grid with step delta_u in [-u_max, u_max],
    excluding the mainlobe region |u - scan_u0| < guard_bw_factor / (N * spacing_wl).
    Every continuous sidelobe point u in U_SL lies within delta_u / 2 of a grid point.
    """
    half_null = guard_bw_factor / (n_elements * spacing_wl)
    n_steps = int(round(2.0 * u_max / delta_u))
    sl: List[float] = []
    for i in range(n_steps + 1):
        u_val = round(-u_max + i * delta_u, 6)
        if abs(u_val - scan_u0) >= half_null:
            sl.append(u_val)
    return tuple(sl)


def compute_tau_cont_margin(
    weights: Sequence[float],
    n_elements: int,
    delta_u: float,
    spacing_wl: float = 0.5,
) -> Tuple[float, float, float]:
    """
    EM-T Stage 2B second-order Peano interpolation remainder deduction for continuous
    sidelobe angular certification with uniform sampling step delta_u:
      x_bar = (1/W) * sum_n w_n * x_n
      L1    = (k0 / W) * sum_n w_n * |x_n - x_bar|,    k0 = 2*pi (x_n in wavelengths)
      L2    = (k0^2 / W) * sum_n w_n * (x_n - x_bar)^2
      Delta_tau_cont(delta_u) = min(0.5 * L1 * delta_u, (1/8) * L2 * delta_u^2)
    Returns (delta_tau_cont, L1, L2).
    """
    if delta_u <= 0.0:
        return 0.0, 0.0, 0.0
    x = element_positions_wl(n_elements, spacing_wl)
    w = np.array(weights, dtype=np.float64)
    W = float(np.sum(w))
    x_bar = float(np.sum(w * x)) / W
    dx = x - x_bar
    k0 = 2.0 * math.pi
    L1 = (k0 / W) * float(np.sum(w * np.abs(dx)))
    L2 = ((k0 * k0) / W) * float(np.sum(w * (dx * dx)))
    margin = min(0.5 * L1 * delta_u, 0.125 * L2 * (delta_u**2))
    return float(margin), float(L1), float(L2)


def sll_db_to_threshold(sll_db: float) -> float:
    """Convert SLL limit in dB (e.g. -13.0) to linear amplitude threshold tau = 10^(sll_db / 20)."""
    return 10.0 ** (sll_db / 20.0)


def inscribed_polygon_factor(k_gon: int) -> float:
    """
    Patch-P0 mandatory regular K-gon inscribed-circle contraction factor cos(pi / K).
    Guarantees that max_k Re(e^{-j alpha_k} z) <= tau * cos(pi / K) strictly implies |z| <= tau.
    """
    if k_gon < 3:
        raise ValueError(f"k_gon must be >= 3, got {k_gon}")
    return math.cos(math.pi / k_gon)


def effective_tau_polygon(cfg: ReflectarrayConfig, k_gon: int) -> float:
    """Effective polygon-contracted threshold tau_eff * cos(pi / K)."""
    return effective_tau(cfg) * inscribed_polygon_factor(k_gon)


def effective_tau(cfg: ReflectarrayConfig) -> float:
    """
    Effective amplitude threshold after deducting continuous-angle Peano safety margin:
      tau_eff = 10^(sll_db_limit / 20) - tau_cont_margin
    If cfg.continuous_angle_cert is True and cfg.delta_u_step > 0, automatically computes
    tau_cont_margin via compute_tau_cont_margin(...) (using max with explicit tau_cont_margin).
    """
    margin = cfg.tau_cont_margin
    if cfg.continuous_angle_cert and cfg.delta_u_step > 0.0:
        auto_margin, _, _ = compute_tau_cont_margin(
            cfg.weights, cfg.n_elements, cfg.delta_u_step, cfg.element_spacing_wl
        )
        margin = max(margin, auto_margin)
    tau_eff = sll_db_to_threshold(cfg.sll_db_limit) - margin
    if tau_eff <= 0.0:
        raise ValueError(f"Non-positive effective tau: {tau_eff} (tau_cont_margin={margin} too large)")
    return tau_eff


def config_to_dict(cfg: ReflectarrayConfig, phase_indices: Sequence[int], tau: float) -> Dict:
    """Serialize configuration for JSON export and independent rational verification."""
    tau_disc = sll_db_to_threshold(cfg.sll_db_limit)
    margin = cfg.tau_cont_margin
    if cfg.continuous_angle_cert and cfg.delta_u_step > 0.0:
        auto_margin, _, _ = compute_tau_cont_margin(
            cfg.weights, cfg.n_elements, cfg.delta_u_step, cfg.element_spacing_wl
        )
        margin = max(margin, auto_margin)
    return {
        "name": cfg.name,
        "n_elements": cfg.n_elements,
        "bit_allocation": list(cfg.bit_allocation),
        "total_bits": int(sum(cfg.bit_allocation)),
        "weights": [str(Fraction(w).limit_denominator(10**9)) for w in cfg.weights],
        "scan_u0": str(Fraction(cfg.scan_u0).limit_denominator(10**9)),
        "focal_ratio": str(Fraction(cfg.focal_ratio).limit_denominator(10**9)),
        "element_spacing_wl": str(Fraction(cfg.element_spacing_wl).limit_denominator(10**9)),
        "phase_indices": [int(i) for i in phase_indices],
        "sll_db_limit": cfg.sll_db_limit,
        "continuous_angle_cert": bool(cfg.continuous_angle_cert),
        "delta_u_step": str(Fraction(cfg.delta_u_step).limit_denominator(10**9)),
        "tau_discrete": str(Fraction(tau_disc).limit_denominator(10**9)),
        "tau_cont_margin": str(Fraction(margin).limit_denominator(10**9)),
        "tau": str(Fraction(tau).limit_denominator(10**9)),
        "sidelobe_angles_u": [str(Fraction(u).limit_denominator(10**9)) for u in cfg.sidelobe_angles_u],
        "deformation_modes": [
            [str(Fraction(v).limit_denominator(10**9)) for v in mode]
            for mode in cfg.deformation_modes
        ],
        "mode_bounds": [
            [str(Fraction(lo).limit_denominator(10**9)), str(Fraction(hi).limit_denominator(10**9))]
            for lo, hi in cfg.mode_bounds
        ],
    }
