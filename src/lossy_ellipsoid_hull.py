"""
EM-T Stage 4A: Real Lossy Amplitude-Phase Coupled Hull & Thermoelastic Strain-Energy Ellipsoid
plus 2D Planar Reflectarray Physics Model (lossy_ellipsoid_hull.py).

Implements:
  1. Thermoelastic strain-energy ellipsoid phase half-width reduction:
       h_n^ellip = min(sum_m |Phi_{m,n}| * Delta_d_m,  gamma_therm * sqrt(sum_m (Phi_{m,n} * Delta_d_m)^2))
  2. Lossy annular sector rotated 1D convex/concave hull for z = rho * cos(psi), rho in [rho_lo, rho_hi]:
       - Positive half-plane (c_min >= 0): rho_lo * L_cos <= z <= rho_hi * U_cos
       - Negative half-plane (c_max <= 0): rho_hi * L_cos <= z <= rho_lo * U_cos
       - Sign-crossing mixed region      : z <= rho_hi * U_cos + (rho_hi - rho_lo) * max(0, -c_min)
                                           z >= rho_hi * L_cos - (rho_hi - rho_lo) * max(0,  c_max)
  3. 2D planar reflectarray model (8x8 = 64 and 32x32 = 1024), 4-mode Zernike-like thermal
     deformation basis, 2D continuous solid-angle Peano deduction, and passive MoM-like
     near-field mutual coupling matrix M = I + C with ||M||_2 <= 1.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from rotated_hull import HullLine, build_cos_exact_hull_1d


@dataclass(frozen=True)
class PlanarReflectarray2DConfig:
    """Configuration for a 2D N_x x N_y planar lossy reflectarray."""

    name: str
    nx: int
    ny: int
    bit_allocation: Tuple[int, ...]  # length N = nx * ny
    weights: Tuple[float, ...]  # normalized sum(w) = 1.0
    scan_u0: float
    scan_v0: float
    focal_ratio: float = 0.75
    spacing_wl: float = 0.5
    rho_lo: float = 0.85  # real varactor/PIN return-loss amplitude lower bound
    rho_hi: float = 0.98  # real varactor/PIN return-loss amplitude upper bound
    gamma_therm: float = 1.2  # 4-mode thermoelastic strain-energy ellipsoid radius
    sll_db_limit: float = -15.0
    tau_cont_margin: float = 0.0
    tau_mc_margin: float = 0.0  # optional mutual-coupling safety deduction
    sidelobe_uv: Tuple[Tuple[float, float], ...] = ()
    deformation_modes: Tuple[Tuple[float, ...], ...] = ()  # shape (M, N)
    mode_half_widths: Tuple[float, ...] = ()  # symmetric Delta d_m >= 0
    phase_indices: Optional[Tuple[int, ...]] = None

    @property
    def n_elements(self) -> int:
        return self.nx * self.ny

    @property
    def tau_discrete(self) -> float:
        return 10.0 ** (self.sll_db_limit / 20.0)

    @property
    def tau_eff(self) -> float:
        val = self.tau_discrete - self.tau_cont_margin - self.tau_mc_margin
        if val <= 0.0:
            raise ValueError(f"Non-positive tau_eff={val}")
        return val


def planar_element_coords_wl(nx: int, ny: int, spacing_wl: float = 0.5) -> Tuple[np.ndarray, np.ndarray]:
    """Centered 2D element coordinates (x_n, y_n) in wavelengths, row-major order."""
    ix = (np.arange(nx, dtype=np.float64) - 0.5 * (nx - 1)) * spacing_wl
    iy = (np.arange(ny, dtype=np.float64) - 0.5 * (ny - 1)) * spacing_wl
    xx, yy = np.meshgrid(ix, iy, indexing="ij")
    return xx.ravel(), yy.ravel()


def planar_feed_taper_weights(
    nx: int,
    ny: int,
    focal_ratio: float = 0.75,
    feed_q: float = 6.0,
    spacing_wl: float = 0.5,
) -> Tuple[float, ...]:
    """2D horn-feed illumination amplitude taper cos^q(theta_f) / r, normalized to sum(w) = 1.0."""
    x, y = planar_element_coords_wl(nx, ny, spacing_wl)
    aperture = max(nx, ny) * spacing_wl
    f_len = focal_ratio * aperture
    r = np.sqrt(f_len**2 + x**2 + y**2)
    cos_tf = f_len / r
    raw = (cos_tf**feed_q) * (f_len / r)
    w = raw / np.sum(raw)
    w_q = [round(float(v), 8) for v in w]
    s = sum(w_q)
    return tuple(v / s for v in w_q)


def planar_feed_phase_rad(
    nx: int,
    ny: int,
    focal_ratio: float = 0.75,
    spacing_wl: float = 0.5,
) -> np.ndarray:
    """Spherical-wave feed phase -2*pi*(r_n - F) for 2D planar reflectarray."""
    if focal_ratio <= 0.0:
        return np.zeros(nx * ny, dtype=np.float64)
    x, y = planar_element_coords_wl(nx, ny, spacing_wl)
    aperture = max(nx, ny) * spacing_wl
    f_len = focal_ratio * aperture
    r = np.sqrt(f_len**2 + x**2 + y**2)
    return -2.0 * math.pi * (r - f_len)


def build_2d_thermal_modes(nx: int, ny: int) -> Tuple[Tuple[float, ...], ...]:
    """
    4-mode 2D Zernike-like thermoelastic surface deformation basis (each normalized to max |Phi|=1):
      Mode 0: Defocus (radial thermal bow)      : r^2 - mean(r^2)
      Mode 1: Astigmatism (saddle bend)         : x^2 - y^2
      Mode 2: Coma-X (asymmetric gradient)      : x * (r^2 - 0.5)
      Mode 3: Twist / Oblique Astigmatism       : x * y
    """
    xi = np.linspace(-1.0, 1.0, nx)
    yi = np.linspace(-1.0, 1.0, ny)
    xx, yy = np.meshgrid(xi, yi, indexing="ij")
    x = xx.ravel()
    y = yy.ravel()
    r2 = x**2 + y**2

    raw_modes = [
        r2 - np.mean(r2),
        x**2 - y**2,
        x * (r2 - 0.5),
        x * y,
    ]
    out: List[Tuple[float, ...]] = []
    for m in raw_modes:
        m_norm = m / np.max(np.abs(m))
        out.append(tuple(round(float(v), 6) for v in m_norm))
    return tuple(out)


def build_concentric_hetero_bits_2d(nx: int, ny: int) -> Tuple[int, ...]:
    """
    Construct a concentric-ring 2D heterogeneous ladder with EXACTLY 2*nx*ny total bits
    (matching homogeneous 2-bit budget):
      - Innermost 25% elements (highest feed illumination): 4-bit
      - Middle 50% ring elements                          : 2-bit
      - Outermost 25% corner/edge elements (lowest taper) : 0-bit
    """
    x, y = planar_element_coords_wl(nx, ny, 0.5)
    r2 = x**2 + y**2
    n = nx * ny
    order = np.argsort(r2)
    bits = [2] * n
    n_quarter = n // 4
    for idx in order[:n_quarter]:
        bits[int(idx)] = 4
    for idx in order[-n_quarter:]:
        bits[int(idx)] = 0
    assert sum(bits) == 2 * n
    return tuple(bits)


def quantize_2d_phases_nearest(cfg: PlanarReflectarray2DConfig) -> Tuple[Tuple[int, ...], np.ndarray]:
    """Nearest-neighbor discrete phase quantization for 2D planar reflectarray."""
    x, y = planar_element_coords_wl(cfg.nx, cfg.ny, cfg.spacing_wl)
    phi_feed = planar_feed_phase_rad(cfg.nx, cfg.ny, cfg.focal_ratio, cfg.spacing_wl)
    ideal = -(2.0 * math.pi * (x * cfg.scan_u0 + y * cfg.scan_v0) + phi_feed)
    indices: List[int] = []
    phases = np.zeros(cfg.n_elements, dtype=np.float64)
    for i, b in enumerate(cfg.bit_allocation):
        levels = 1 << b
        if levels == 1:
            idx = 0
        else:
            step = 2.0 * math.pi / levels
            idx = int(round((ideal[i] % (2.0 * math.pi)) / step)) % levels
        indices.append(idx)
        phases[i] = idx * (2.0 * math.pi / levels)
    return tuple(indices), phases


def nominal_2d_phases(cfg: PlanarReflectarray2DConfig, u: float, v: float, psi: np.ndarray) -> np.ndarray:
    """Nominal total phase theta_n(u, v) = 2*pi*(x_n*u + y_n*v) + phi_feed_n + psi_n."""
    x, y = planar_element_coords_wl(cfg.nx, cfg.ny, cfg.spacing_wl)
    phi_feed = planar_feed_phase_rad(cfg.nx, cfg.ny, cfg.focal_ratio, cfg.spacing_wl)
    return 2.0 * math.pi * (x * u + y * v) + phi_feed + psi


def compute_2d_peano_cont_margin(
    weights: Sequence[float],
    nx: int,
    ny: int,
    delta_u: float,
    delta_v: float,
    spacing_wl: float = 0.5,
) -> float:
    """2D second-order Peano interpolation remainder deduction over (Delta_u, Delta_v)."""
    x, y = planar_element_coords_wl(nx, ny, spacing_wl)
    w = np.array(weights, dtype=np.float64)
    W = float(np.sum(w))
    dx = x - float(np.sum(w * x)) / W
    dy = y - float(np.sum(w * y)) / W
    k0 = 2.0 * math.pi
    l2x = (k0**2 / W) * float(np.sum(w * dx * dx))
    l2y = (k0**2 / W) * float(np.sum(w * dy * dy))
    l2xy = (k0**2 / W) * float(np.sum(w * np.abs(dx * dy)))
    return 0.125 * (l2x * delta_u**2 + 2.0 * l2xy * delta_u * delta_v + l2y * delta_v**2)


def compute_ellipsoid_phase_half_widths(
    Phi: np.ndarray,
    mode_half_widths: Sequence[float],
    gamma_therm: float,
) -> Tuple[np.ndarray, np.ndarray, float]:
    """
    Compute element-wise phase half-widths under hypercube box vs thermoelastic ellipsoid:
      h_box[n]   = sum_m |Phi[m, n]| * Delta_d_m
      h_ellip[n] = min(h_box[n], gamma_therm * sqrt(sum_m (Phi[m, n] * Delta_d_m)^2))
    Returns (h_ellip, h_box, mean_shrinkage_pct).
    """
    dd = np.array(mode_half_widths, dtype=np.float64)[:, None]  # (M, 1)
    scaled = np.abs(Phi) * dd
    h_box = np.sum(scaled, axis=0)
    h_ellip_raw = gamma_therm * np.sqrt(np.sum(scaled**2, axis=0))
    h_ellip = np.minimum(h_box, h_ellip_raw)
    nonzero = h_box > 1e-12
    shrink_pct = float(100.0 * np.mean(1.0 - h_ellip[nonzero] / h_box[nonzero])) if np.any(nonzero) else 0.0
    return h_ellip, h_box, shrink_pct


def _cos_interval_minmax(psi_lo: float, psi_hi: float) -> Tuple[float, float]:
    """Exact (c_min, c_max) of cos(psi) on [psi_lo, psi_hi]."""
    two_pi = 2.0 * math.pi
    has_max = math.ceil(psi_lo / two_pi) <= math.floor(psi_hi / two_pi)
    has_min = math.ceil((psi_lo - math.pi) / two_pi) <= math.floor((psi_hi - math.pi) / two_pi)
    clo = math.cos(psi_lo)
    chi = math.cos(psi_hi)
    c_max = 1.0 if has_max else max(clo, chi)
    c_min = -1.0 if has_min else min(clo, chi)
    return c_min, c_max


def _bisect_lossy_gu(phi_lo: float, phi_hi: float, rho_hi: float, rho_lo: float, tol: float = 1e-13) -> float:
    """
    Find unique root p_u* in (phi_lo, pi/2) where tangent to rho_hi*cos(p) passes through (phi_hi, rho_lo*cos(phi_hi)):
      g_u^lossy(p) = rho_hi * (cos(p) + (p - phi_hi) * sin(p)) - rho_lo * cos(phi_hi) = 0.
    Returns conservative left endpoint where g_u^lossy >= 0.
    """
    a = phi_lo
    b = 0.5 * math.pi
    rhs_val = rho_lo * math.cos(phi_hi)
    for _ in range(80):
        mid = 0.5 * (a + b)
        val = rho_hi * (math.cos(mid) + (mid - phi_hi) * math.sin(mid)) - rhs_val
        if val > 0.0:
            a = mid
        else:
            b = mid
        if b - a <= tol:
            break
    return a


def _bisect_lossy_gl(phi_lo: float, phi_hi: float, rho_hi: float, rho_lo: float, tol: float = 1e-13) -> float:
    """
    Find unique root p_l* in (pi/2, phi_hi) where tangent to rho_hi*cos(p) passes through (phi_lo, rho_lo*cos(phi_lo)):
      g_l^lossy(p) = rho_hi * (cos(p) + (p - phi_lo) * sin(p)) - rho_lo * cos(phi_lo) = 0.
    Returns conservative right endpoint where g_l^lossy <= 0.
    """
    a = 0.5 * math.pi
    b = phi_hi
    rhs_val = rho_lo * math.cos(phi_lo)
    for _ in range(80):
        mid = 0.5 * (a + b)
        val = rho_hi * (math.cos(mid) + (mid - phi_lo) * math.sin(mid)) - rhs_val
        if val > 0.0:
            a = mid
        else:
            b = mid
        if b - a <= tol:
            break
    return b


def build_lossy_annular_hull_1d(
    psi_lo: float,
    psi_hi: float,
    rho_lo: float,
    rho_hi: float,
    inflection_split: bool = True,
) -> Tuple[int, List[HullLine], str, float, float]:
    """
    EM-T Stage 4A + Patch-P0 Inflection-Split lossy annular sector rotated 1D convex/concave hull
    for z = rho * cos(psi), rho in [rho_lo, rho_hi], psi in [psi_lo, psi_hi].

    When inflection_split=True and [phi_lo, phi_hi] crosses +/- pi/2 (width <= pi), splits at +/- pi/2
    into I_+ (cos >= 0) and I_- (cos <= 0) and computes the exact two-piece outer convex hull
    with ZERO constant bias (eliminating the mixed-region (rho_hi - rho_lo) bias).
    """
    period_m, base_lines = build_cos_exact_hull_1d(psi_lo, psi_hi)
    c_min, c_max = _cos_interval_minmax(psi_lo, psi_hi)
    lossy_lines: List[HullLine] = []

    if c_min >= 0.0:
        region = "pos"
        for ln in base_lines:
            scale = rho_hi if ln.is_upper else rho_lo
            lossy_lines.append(
                HullLine(
                    k=scale * ln.k,
                    b=scale * ln.b,
                    is_upper=ln.is_upper,
                    kind=ln.kind,
                    p_reduced=ln.p_reduced,
                )
            )
        return period_m, lossy_lines, region, c_min, c_max

    if c_max <= 0.0:
        region = "neg"
        for ln in base_lines:
            scale = rho_lo if ln.is_upper else rho_hi
            lossy_lines.append(
                HullLine(
                    k=scale * ln.k,
                    b=scale * ln.b,
                    is_upper=ln.is_upper,
                    kind=ln.kind,
                    p_reduced=ln.p_reduced,
                )
            )
        return period_m, lossy_lines, region, c_min, c_max

    # Sign-crossing region (c_min < 0 < c_max)
    two_pi = 2.0 * math.pi
    half_pi = 0.5 * math.pi
    phi_lo = psi_lo - two_pi * period_m
    phi_hi = psi_hi - two_pi * period_m
    width = phi_hi - phi_lo

    if inflection_split and width <= math.pi + 1e-12:
        def add_scaled_tan(p: float, scale: float, is_upper: bool) -> None:
            k = -scale * math.sin(p)
            b_tilde = scale * (math.cos(p) + p * math.sin(p))
            lossy_lines.append(
                HullLine(
                    k=k,
                    b=b_tilde - two_pi * period_m * k,
                    is_upper=is_upper,
                    kind="lossy_tangent",
                    p_reduced=p,
                )
            )

        def add_lossy_sec(y_lo: float, y_hi: float, is_upper: bool) -> None:
            k = (y_hi - y_lo) / width
            b_tilde = y_lo - k * phi_lo
            lossy_lines.append(
                HullLine(
                    k=k,
                    b=b_tilde - two_pi * period_m * k,
                    is_upper=is_upper,
                    kind="lossy_secant",
                    p_reduced=None,
                )
            )

        # Case 3: phi_lo < +pi/2 < phi_hi
        if phi_lo < half_pi < phi_hi:
            gu_lo = rho_hi * (math.cos(phi_lo) + (phi_lo - phi_hi) * math.sin(phi_lo)) - rho_lo * math.cos(phi_hi)
            if gu_lo > 1e-12:
                p_u = _bisect_lossy_gu(phi_lo, phi_hi, rho_hi, rho_lo)
                add_scaled_tan(phi_lo, rho_hi, is_upper=True)
                add_scaled_tan(p_u, rho_hi, is_upper=True)
                if p_u - phi_lo > 1e-6:
                    add_scaled_tan(0.5 * (phi_lo + p_u), rho_hi, is_upper=True)
            else:
                add_lossy_sec(rho_hi * math.cos(phi_lo), rho_lo * math.cos(phi_hi), is_upper=True)

            gl_hi = rho_hi * (math.cos(phi_hi) + (phi_hi - phi_lo) * math.sin(phi_hi)) - rho_lo * math.cos(phi_lo)
            if gl_hi < -1e-12:
                p_l = _bisect_lossy_gl(phi_lo, phi_hi, rho_hi, rho_lo)
                add_scaled_tan(phi_hi, rho_hi, is_upper=False)
                add_scaled_tan(p_l, rho_hi, is_upper=False)
            else:
                add_lossy_sec(rho_lo * math.cos(phi_lo), rho_hi * math.cos(phi_hi), is_upper=False)
            return period_m, lossy_lines, "split_pos_halfpi", c_min, c_max

        # Case 4: phi_lo < -pi/2 < phi_hi -> mirror to [-phi_hi, -phi_lo]
        if phi_lo < -half_pi < phi_hi:
            m_lo = -phi_hi
            m_hi = -phi_lo
            gu_lo = rho_hi * (math.cos(m_lo) + (m_lo - m_hi) * math.sin(m_lo)) - rho_lo * math.cos(m_hi)
            if gu_lo > 1e-12:
                p_u = -_bisect_lossy_gu(m_lo, m_hi, rho_hi, rho_lo)
                add_scaled_tan(phi_hi, rho_hi, is_upper=True)
                add_scaled_tan(p_u, rho_hi, is_upper=True)
                if phi_hi - p_u > 1e-6:
                    add_scaled_tan(0.5 * (phi_hi + p_u), rho_hi, is_upper=True)
            else:
                add_lossy_sec(rho_lo * math.cos(phi_lo), rho_hi * math.cos(phi_hi), is_upper=True)

            gl_hi = rho_hi * (math.cos(m_hi) + (m_hi - m_lo) * math.sin(m_hi)) - rho_lo * math.cos(m_lo)
            if gl_hi < -1e-12:
                p_l = -_bisect_lossy_gl(m_lo, m_hi, rho_hi, rho_lo)
                add_scaled_tan(phi_lo, rho_hi, is_upper=False)
                add_scaled_tan(p_l, rho_hi, is_upper=False)
            else:
                add_lossy_sec(rho_hi * math.cos(phi_lo), rho_lo * math.cos(phi_hi), is_upper=False)
            return period_m, lossy_lines, "split_neg_halfpi", c_min, c_max

    # Fallback: Stage 8 mixed-region constant-bias hull
    region = "mixed"
    drho = rho_hi - rho_lo
    bias_u = drho * max(0.0, -c_min)
    bias_l = drho * max(0.0, c_max)
    for ln in base_lines:
        if ln.is_upper:
            lossy_lines.append(
                HullLine(
                    k=rho_hi * ln.k,
                    b=rho_hi * ln.b + bias_u,
                    is_upper=True,
                    kind=ln.kind,
                    p_reduced=ln.p_reduced,
                )
            )
        else:
            lossy_lines.append(
                HullLine(
                    k=rho_hi * ln.k,
                    b=rho_hi * ln.b - bias_l,
                    is_upper=False,
                    kind=ln.kind,
                    p_reduced=ln.p_reduced,
                )
            )
    return period_m, lossy_lines, region, c_min, c_max


def lossy_interval_prescreen_bound(
    theta: np.ndarray,
    h_ellip: np.ndarray,
    weights: np.ndarray,
    alpha_k: float,
    rho_lo: float,
    rho_hi: float,
) -> float:
    """Lossless interval upper bound on sum_n w_n * rho_n * cos(theta_n + delta_n - alpha_k)."""
    psi_lo = theta - h_ellip - alpha_k
    psi_hi = theta + h_ellip - alpha_k
    two_pi = 2.0 * math.pi
    contains_peak = np.ceil(psi_lo / two_pi) <= np.floor(psi_hi / two_pi)
    c_max = np.where(contains_peak, 1.0, np.maximum(np.cos(psi_lo), np.cos(psi_hi)))
    # If c_max >= 0, max(rho * c) = rho_hi * c_max; if c_max < 0, max(rho * c) = rho_lo * c_max
    z_max = np.where(c_max >= 0.0, rho_hi * c_max, rho_lo * c_max)
    return float(np.sum(weights * z_max))


def evaluate_lossy_2d_af(
    cfg: PlanarReflectarray2DConfig,
    u: float,
    v: float,
    d: Sequence[float],
    psi: np.ndarray,
    rho_vec: Optional[np.ndarray] = None,
    coupling_matrix: Optional[np.ndarray] = None,
) -> complex:
    """Evaluate exact nonlinear lossy 2D array factor (optionally with complex mutual coupling M = I + C)."""
    theta = nominal_2d_phases(cfg, u, v, psi)
    Phi = np.array(cfg.deformation_modes, dtype=np.float64)
    delta = np.array(d, dtype=np.float64) @ Phi if Phi.size > 0 else np.zeros(cfg.n_elements)
    rho = rho_vec if rho_vec is not None else np.full(cfg.n_elements, 0.5 * (cfg.rho_lo + cfg.rho_hi))
    w = np.array(cfg.weights, dtype=np.float64)
    # Excitation vector before steering observation angle (u, v):
    # Wait: mutual coupling acts on the aperture currents (w * rho * exp(j*(phi_feed + psi + delta)))!
    if coupling_matrix is None:
        phasors = w * rho * np.exp(1j * (theta + delta))
        return complex(np.sum(phasors))

    x, y = planar_element_coords_wl(cfg.nx, cfg.ny, cfg.spacing_wl)
    phi_feed = planar_feed_phase_rad(cfg.nx, cfg.ny, cfg.focal_ratio, cfg.spacing_wl)
    aperture_exc = w * rho * np.exp(1j * (phi_feed + psi + delta))
    coupled_exc = coupling_matrix @ aperture_exc
    steer = np.exp(1j * 2.0 * math.pi * (x * u + y * v))
    return complex(np.sum(coupled_exc * steer))


def build_passive_mutual_coupling_matrix(
    nx: int,
    ny: int,
    spacing_wl: float = 0.5,
    coupling_strength: float = 0.008,
) -> Tuple[np.ndarray, float, float]:
    """
    Construct a physically passive complex near-field mutual coupling matrix M = I + C
    modeling 1/r * exp(-j*k0*r) inter-element coupling, scaled so ||M||_2 <= 1.0 strictly
    (passive energy conservation).
    Returns (M, norm_M_2, norm_C_2).
    """
    x, y = planar_element_coords_wl(nx, ny, spacing_wl)
    n = nx * ny
    dx = x[:, None] - x[None, :]
    dy = y[:, None] - y[None, :]
    dist = np.sqrt(dx**2 + dy**2)
    C = np.zeros((n, n), dtype=np.complex128)
    mask = dist > 1e-9
    C[mask] = coupling_strength * np.exp(-1j * 2.0 * math.pi * dist[mask]) / (dist[mask] ** 1.5)
    # Enforce strict passivity ||I + C||_2 <= 1.0 by scaling diag(I) slightly if needed
    M_raw = np.eye(n, dtype=np.complex128) + C
    s_max = float(np.linalg.norm(M_raw, 2))
    if s_max > 1.0:
        M = M_raw / s_max
        C_eff = M - np.eye(n, dtype=np.complex128)
    else:
        M = M_raw
        C_eff = C
    return M, float(np.linalg.norm(M, 2)), float(np.linalg.norm(C_eff, 2))
