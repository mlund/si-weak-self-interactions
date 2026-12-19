import csv
from itertools import groupby
from pathlib import Path

import numpy as np
import pytest

from hsy_saxs.hsy import HsyFluid, bjerrum_length, debye_length

SIGMA = 30.0


def uncharged(phi):
    return HsyFluid(
        diameter=SIGMA,
        volume_fraction=phi,
        charge=0.0,
        debye_length=20.0,
        bjerrum_length=7.0,
    )


def s0(fluid):
    return fluid.structure_factor([1e-4])[0]


def test_uncharged_spheres_follow_percus_yevick():
    # PY compressibility (1-phi)^4/(1+2phi)^2 = 0.8^4/1.4^2 at phi = 0.2
    assert s0(uncharged(0.2)) == pytest.approx(0.208980, rel=1e-4)


def duello_cases():
    # S(q) from duello's Rust HSY (src/nbody/hsy.rs), an independent implementation.
    path = Path(__file__).parent / "data" / "duello_hsy_reference.csv"
    with path.open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    cases = []
    for name, group in groupby(rows, key=lambda r: r["case"]):
        group = list(group)
        first = group[0]
        fluid = HsyFluid(
            diameter=float(first["diameter"]),
            volume_fraction=float(first["volume_fraction"]),
            charge=float(first["charge"]),
            debye_length=float(first["debye_length"]),
            bjerrum_length=float(first["bjerrum_length"]),
        )
        q = [float(r["q"]) for r in group]
        s = [float(r["s"]) for r in group]
        cases.append(pytest.param(fluid, q, s, id=name))
    return cases


@pytest.mark.parametrize(("fluid", "q", "expected"), duello_cases())
def test_matches_duello(fluid, q, expected):
    np.testing.assert_allclose(fluid.structure_factor(q), expected, rtol=1e-8)


def number_density(phi):
    return 6 * phi / (np.pi * SIGMA**3)


def test_dilute_weak_charges_follow_linearised_msa():
    # MSA to first order in n: c(r) = -beta w(r) outside the core, so
    # S(0) - 1 = -n [4 pi sigma^3/3 + int 4 pi r^2 beta w dr], integrated by hand.
    lb, z, kappa, phi = 7.0, 2.0, 0.1, 1e-4
    fluid = HsyFluid(SIGMA, phi, z, 1 / kappa, lb)
    core = 4 * np.pi * SIGMA**3 / 3
    yukawa = (
        4
        * np.pi
        * lb
        * z**2
        / (1 + kappa * SIGMA / 2) ** 2
        * (SIGMA / kappa + 1 / kappa**2)
    )
    assert s0(fluid) - 1 == pytest.approx(
        -number_density(phi) * (core + yukawa), rel=0.01
    )


def pair_correlation(fluid, r):
    """g(r) = 1 + int q (S - 1) sin(qr) dq / (2 pi^2 n r), midpoint rule."""
    dq = 1e-3
    q = (np.arange(20_000) + 0.5) * dq
    s = fluid.structure_factor(q)
    integral = np.sum(q * (s - 1) * np.sin(q * r)) * dq
    return 1 + integral / (2 * np.pi**2 * number_density(fluid.volume_fraction) * r)


def test_strong_repulsion_keeps_pair_correlation_non_negative():
    # beta w(sigma) ~ 12 kT, where the plain MSA gives g(sigma) < 0.
    phi, z, lb = 0.01, 10.0, 7.0
    fluid = HsyFluid(SIGMA, phi, z, debye_length(SIGMA, phi, z, lb), lb)
    assert pair_correlation(fluid, SIGMA / 2) == pytest.approx(0, abs=0.02)
    lowest = min(pair_correlation(fluid, SIGMA * (1 + i / 20)) for i in range(40))
    assert lowest > -0.02


def test_a_trace_of_charge_is_still_percus_yevick():
    fluid = HsyFluid(SIGMA, 0.2, 1e-13, np.inf, 7.0)
    assert s0(fluid) == pytest.approx(0.208980, rel=1e-4)


def test_an_undefined_fluid_has_no_solution_rather_than_an_error():
    assert HsyFluid(SIGMA, np.nan, 5.0, 20.0, 7.0).structure_factor([0.1]) is None


def test_salt_free_screening_is_from_counterions_only():
    # Eq S11 without salt: kappa^2 = 4 pi lB n |Z|; BPTI at 6.12 mM (Table 2: 2.16 nm).
    n = 6.12e-3 * 6.02214076e23 / 1e27
    sigma = 24.6
    phi = n * np.pi * sigma**3 / 6
    expected = (4 * np.pi * 7.12 * n * 6.6) ** -0.5
    assert debye_length(sigma, phi, 6.6, 7.12) == pytest.approx(expected, rel=1e-12)
    assert expected == pytest.approx(21.6, rel=0.02)


def test_salt_adds_two_ions_per_pair():
    # Eq S11: k^2 = (lB/sigma)(24 phi |Z| + 8 pi n_S sigma^3)
    n_salt = 0.1 * 6.02214076e23 / 1e27
    neutral = debye_length(SIGMA, 0.01, 0.0, 7.0, salt_number_density=n_salt)
    assert neutral == pytest.approx((8 * np.pi * 7.0 * n_salt) ** -0.5, rel=1e-12)


@pytest.mark.parametrize(("celsius", "expected"), [(20, 7.12), (25, 7.16)])
def test_bjerrum_length_of_water(celsius, expected):
    # Water: eps_r = 80.1 at 20 C and 78.4 at 25 C (CRC Handbook).
    assert bjerrum_length(273.15 + celsius) == pytest.approx(expected, abs=0.01)
