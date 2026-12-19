"""Hard-sphere Yukawa (HSY) structure factor in the MPB-RMSA.

Equation numbers refer to the Supporting Information (SI) of Kaieda et al.,
J. Phys. Chem. B 118, 10111 (2014). The MSA is solved by Wiener-Hopf
factorization (eqs S13-S36), with the misprint corrections listed on SI
p. S7-S8: W's sign (eq S34), exp(k) in omega (eq S21), k (not b) in U and V
(eq S18), and K = gamma exp(-k) >= 0 (eq S32). Lengths are in Å.
"""

import cmath
import math
from dataclasses import dataclass

import numpy as np
from scipy.constants import Boltzmann, e, epsilon_0

# e^2 / (4 pi eps0 k_B), Å K
_BJERRUM_AT_UNIT_PERMITTIVITY = e**2 / (4 * math.pi * epsilon_0 * Boltzmann) * 1e10

# Keeps phi* = phi/s^3 well inside the fluid range while Newton searches.
_MAX_RESCALED_PHI = 0.5


@dataclass(frozen=True)
class HsyFluid:
    """Charged hard spheres in a neutralizing background (eq S9).

    Parameters
    ----------
    diameter
        Hard-sphere diameter σ, Å.
    volume_fraction
        φ = n σ³ π/6.
    charge
        Net charge per sphere, e.
    debye_length
        κ⁻¹ from eq S11, Å; ``inf`` without screening.
    bjerrum_length
        λ_B, Å.
    """

    diameter: float
    volume_fraction: float
    charge: float
    debye_length: float
    bjerrum_length: float

    def structure_factor(self, q):
        """S(q) at wave vectors ``q`` (Å⁻¹), in the MPB-RMSA.

        Returns
        -------
        numpy.ndarray or None
            One value per ``q``; ``None`` where the rescaling finds no
            physical solution (dense and strongly repulsive).
        """
        try:
            reduced = _mpb_rmsa(self)
            if reduced is None:
                return None
            solution = reduced.solve()
        except (ValueError, ZeroDivisionError, OverflowError):
            return None
        # Q -> 0 is 0/0 in G and H (eq S8); this floor is far below any measured q.
        x = np.maximum(np.asarray(q, dtype=float) * reduced.sigma, 1e-3)
        s = solution.structure_factor(x)
        return s if np.all(np.isfinite(s)) else None


def bjerrum_length(temperature):
    """λ_B (Å) in water at ``temperature`` (K).

    Uses ε_r(T) of Malmberg & Maryott, J. Res. Natl. Bur. Stand. 56, 1 (1956).
    """
    t = temperature - 273.15
    permittivity = 87.740 - 0.40008 * t + 9.398e-4 * t**2 - 1.410e-6 * t**3
    return _BJERRUM_AT_UNIT_PERMITTIVITY / (permittivity * temperature)


def debye_length(
    diameter, volume_fraction, charge, bjerrum_length, salt_number_density=0.0
):
    """κ⁻¹ (Å) from monovalent salt plus the spheres' counterions, eq S11.

    Parameters
    ----------
    diameter, volume_fraction, charge, bjerrum_length
        As in `HsyFluid`.
    salt_number_density
        Monovalent salt pairs per Å³.
    """
    k_squared = (bjerrum_length / diameter) * (
        24 * volume_fraction * abs(charge)
        + 8 * math.pi * salt_number_density * diameter**3
    )
    return diameter / math.sqrt(k_squared) if k_squared > 0 else math.inf


@dataclass(frozen=True)
class _Reduced:
    """Dimensionless model: diameter σ, volume fraction φ, coupling γ, screening k = κσ."""

    sigma: float
    phi: float
    gamma: float
    k: float

    @classmethod
    def rescaled(cls, sigma, phi, gamma_mod, k_mod, s):
        """Eq S41; s = 1 is eq S39."""
        phi = phi / s**3
        return cls(
            sigma=sigma / s,
            phi=phi,
            gamma=gamma_mod * s / (1 - phi) ** 2,
            k=k_mod / s - 2 * phi ** (1 / 3) * math.log(1 - phi),
        )

    def solve(self):
        # Below this the Yukawa algebra is 0/0, yet indistinguishable from PY.
        if self.gamma * math.exp(-self.k) < 1e-10:
            return _Solution.hard_spheres(self.phi)
        return _Solution.yukawa(self.phi, self.gamma, self.k)


def _mpb_rmsa(fluid):
    """Rescale σ by steps 1-6 of the MPB-RMSA (eqs S37-S42); ``None`` if no root."""
    sigma = fluid.diameter
    phi = fluid.volume_fraction
    # S37's 1/(1-phi) and S38's sqrt(1-phi) cancel: k_mod is the plain S11 k.
    k_mod = sigma / fluid.debye_length
    # S38 applied to S10's gamma leaves S10 evaluated at k_mod.
    gamma_mod = (
        fluid.bjerrum_length
        / sigma
        * math.exp(k_mod)
        / (1 + k_mod / 2) ** 2
        * fluid.charge**2
    )

    def at(s):
        return _Reduced.rescaled(sigma, phi, gamma_mod, k_mod, s)

    def contact(s):
        return at(s).solve().contact()

    if contact(1.0) >= 0:
        return at(1.0)
    # RMSA: grow sigma at fixed n until g(sigma) = 0; the true core no longer matters.
    smallest = (phi / _MAX_RESCALED_PHI) ** (1 / 3)
    if math.isnan(smallest) or smallest >= 0.99:
        return None
    s = _newton(contact, 0.99, smallest)
    return None if s is None else at(s)


def _newton(f, start, smallest):
    """Root of ``f`` in [smallest, 1] by Newton-Raphson (eq S42)."""
    h = 1e-7
    s = start
    for _ in range(100):
        value = f(s)
        if abs(value) < 1e-6:
            return s
        slope = (f(s + h) - f(s - h)) / (2 * h)
        step = s - value / slope
        if not math.isfinite(step):
            return None
        s = min(max(step, smallest), 1.0)
    return None


@dataclass(frozen=True)
class _Solution:
    """Coefficients of the Wiener-Hopf factor F(Q), eqs S17-S20; beta = 0 is PY."""

    phi: float
    k: float
    coupling: float  # K, eq S32
    a: float
    b: float
    beta: float
    d: float
    p: float
    t: float

    @classmethod
    def hard_spheres(cls, phi):
        """PY limit, eq S7."""
        aux = _Auxiliary(phi, 1.0)
        return cls(phi, 1.0, 0.0, aux.a0, aux.b0, 0.0, 0.0, aux.p, aux.t)

    @classmethod
    def yukawa(cls, phi, gamma, k):
        """Eqs S19-S36."""
        aux = _Auxiliary(phi, k)
        ek = math.exp(-k)
        kk = gamma * ek
        beta = _quartic_root(phi, k, kk)
        d_big = k - aux.a0 * aux.p - aux.b0 * aux.t
        e_big = -6 * phi + aux.delta * (aux.tau * aux.p - aux.rho * aux.t)
        f_big = (
            -6 * phi * (1 - ek) ** 2
            + aux.p * aux.delta * (aux.mu * aux.tau + 3 * phi * k * ek)
            - aux.t * aux.delta * (aux.mu * aux.rho - 0.5 * (1 - 4 * phi) * k * ek)
        )
        d = ((beta * d_big + kk) * ek + beta**2 * e_big) / (beta**2 * f_big)
        omega = d * (1 + k) - (d - 1) * math.exp(k)
        scale = aux.delta * beta
        return cls(
            phi=phi,
            k=k,
            coupling=kk,
            a=aux.a0 + scale * (3 * d * phi * k - omega * aux.tau),
            b=aux.b0 + scale * ((1 - 4 * phi) * k * d / 2 + omega * aux.rho),
            beta=beta,
            d=d,
            p=aux.p,
            t=aux.t,
        )

    def contact(self):
        """g(σ⁺), eq S40."""
        k, d, beta = self.k, self.d, self.beta
        return (
            self.a * (1 + beta * self.p)
            + self.b * (1 + beta * self.t)
            - self.coupling
            + beta * k * (d - 1)
            - 6 * self.phi * beta**2 * (2 * d * (math.cosh(k) - 1) - math.exp(k))
        )

    def structure_factor(self, x):
        """S(Q) at reduced wave vectors Q = qσ, eqs S5, S8, S17, S18."""
        sin, cos = np.sin(x), np.cos(x)
        g_a = (x * cos - sin) / x**3
        g_b = (cos - 1) / x**2
        h_a = (x * sin + cos - 1 - x**2 / 2) / x**3
        h_b = (sin - x) / x**2
        k, d, exp_k = self.k, self.d, math.exp(self.k)
        u = d * k * (cos + k * sin / x) - (d - 1) * k * exp_k
        v = d * k * (sin - k * (cos - 1) / x) + x * (d - (d - 1) * exp_k)
        tail = self.beta / (k**2 + x**2)
        re = 1 - 12 * self.phi * (self.a * g_a + self.b * g_b + tail * u)
        im = -12 * self.phi * (self.a * h_a + self.b * h_b + tail * v)
        return 1 / (re**2 + im**2)


class _Auxiliary:
    """φ- and k-only quantities of eqs S7, S22, S23, S28-S31."""

    def __init__(self, phi, k):
        ek = math.exp(-k)
        self.a0 = (1 + 2 * phi) / (1 - phi) ** 2
        self.b0 = -3 * phi / (2 * (1 - phi) ** 2)
        self.delta = 12 * phi / (k * (1 - phi) ** 2)
        self.mu = 1 - (1 + k) * ek
        self.p = 12 * phi * (self.mu / k**2 - 0.5)
        self.t = 12 * phi / k * (1 - k - ek)
        self.tau = 1 + 2 * phi - 6 * phi / k
        self.rho = 1.5 * phi + (1 - 4 * phi) / k


def _quartic_root(phi, k, kk):
    """Physical root β of eq S33, in closed form (eqs S34, S36)."""
    ek = math.exp(-k)
    w = 18 * phi**2 / ((1 - phi) ** 2 * k**2) * (2 - k - (2 + k) * ek)
    pre = 6 * phi / ((1 - phi) * k**2)
    x = k * ek - pre * (2 - 2 * k - (2 - k**2) * ek) - w
    y = k - pre * (2 - k**2 - 2 * (1 + k) * ek) - w
    xy = x * y
    m = (16 * kk) ** 2 * phi + 3 * kk * (3 * x**2 + 3 * y**2 - 2 * xy)
    big_l = (
        2 * (48 * kk * phi * (x - y)) ** 2
        - 2 * xy**3
        + 3
        * kk
        * phi
        * (2 * xy**2 + 9 * (3 * x**4 - 4 * x**3 * y - 4 * x * y**3 + 3 * y**4))
    )
    # L < 0 is common (e.g. dilute), so R is complex while β stays real.
    r = ((m - cmath.sqrt(kk * big_l / phi)) * (2 * kk * phi**2)) ** (1 / 3)
    c = kk * (32 * kk * phi + xy) / (18 * phi * r)
    gamma_big = (x / (12 * phi)) ** 2 + 2 * kk / (9 * phi)
    lam = r / (6 * phi) ** 2 + c
    b1 = lam + gamma_big
    b2 = (
        -lam
        + 2 * gamma_big
        - (kk * (x - y) + x**3 / (48 * phi)) / (cmath.sqrt(b1) * 18 * phi**2)
    )
    return x / (24 * phi) + ((cmath.sqrt(b2) - cmath.sqrt(b1)) / 2).real
