"""Readers for the SAXS and Monte Carlo data in ``data/raw``.

Every structure factor comes back with q in Å⁻¹, whatever its file used.
"""

import csv
import gzip
import math
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.constants import Avogadro

from hsy_saxs.hsy import HsyFluid, bjerrum_length, debye_length

DATA = Path(__file__).resolve().parents[2] / "data" / "raw"
_EXPERIMENT = DATA / "experimental" / "bpti"
_SWEEP = DATA / "simulations" / "bpti" / "sweep"
_CONDITIONS = DATA / "conditions"
DIGITIZED = DATA / "digitized"
DRAFT_PDF = DATA / "draft-manuscript" / "jpcb2014-draft.pdf"
# Published SI first: where a curve appears twice, the copies agree (tests).
_SOURCES = ("SI Fig. S1", "draft Fig. 4", "draft Fig. 5")
_NM_TO_ANGSTROM = 0.1  # q in nm⁻¹ -> Å⁻¹
_PER_MOLAR = Avogadro * 1e-27  # Å⁻³ per mol/L


@dataclass(frozen=True)
class StructureFactor:
    """S(q) with q in Å⁻¹."""

    q: np.ndarray
    s: np.ndarray


@dataclass(frozen=True)
class Simulation:
    """One Monte Carlo run of 500 BPTI molecules at pH 4.1, no salt.

    Attributes
    ----------
    structure_factor
        From the trajectory (Debyer) when available, else Faunus' on-the-fly S(q).
    structure_factor_source
        Which of the two it is.
    rdf
        (r in Å, g) of protein mass centres, unnormalized as Faunus wrote it.
    charge
        Average net charge ⟨Z⟩, e.
    settings
        Faunus input keywords, as strings.
    """

    structure_factor: StructureFactor
    structure_factor_source: str
    rdf: tuple[np.ndarray, np.ndarray]
    charge: float
    settings: dict[str, str]


def experiment(c_mM, treatment="smooth_5"):
    """SAXS structure factor of BPTI at pH 4.0-4.1 without salt.

    Parameters
    ----------
    c_mM
        Protein concentration: 1.50, 6.12 or 15.5 mM (Table 1).
    treatment
        Form factor used to divide I(q): ``"smooth_5"`` (smoothed dilute
        measurement) or ``"crysol_3"`` (computed by CRYSOL from the crystal structure).
    """
    # Files are named by nominal mg/mL (10, 40, 101); Table 1 links it to mM.
    w = float(_row("table1_saxs_samples.csv", "BPTI", c_mM)["w_mg_per_ml"])
    for path in _EXPERIMENT.glob(f"bpti_sol_sq_*_{treatment}.tbl"):
        if _close(float(path.name.split("_")[3]), w, rel=0.05):
            return _structure_factor(path, _NM_TO_ANGSTROM)
    raise FileNotFoundError(f"no SAXS data at {c_mM} mM ({w} mg/mL) with {treatment}")


def digitized(protein, c_mM, series="experiment", source=None):
    """Structure factor read back from a vector figure; see `hsy_saxs.digitize`.

    Parameters
    ----------
    protein
        ``"BPTI"``, ``"Mb"`` or ``"IFABP"``.
    c_mM
        Protein concentration as in Table 2.
    series
        ``"experiment"`` (SAXS, q < 2 nm⁻¹), ``"cgsb"`` (CGSB model without vdW
        attraction, ε = 0.005 kT), ``"cgsb_eps0.05"`` (with it), ``"cgsb_fixed_charge"``
        (BPTI, ε = 0.005 kT), ``"hsy"`` (the paper's HSY curve) or ``"hard_sphere"``.
        Simulations cover q = 0.5-3 nm⁻¹.
    source
        ``"SI Fig. S1"``, ``"draft Fig. 4"`` or ``"draft Fig. 5"``; by default
        the first in that order that has the curve.
    """
    curves = {}
    for row in _rows(DIGITIZED / "structure_factors.csv", protein, c_mM, series):
        curves.setdefault(row["source"], []).append(
            (float(row["q_per_nm"]), float(row["S"]))
        )
    for name in (source,) if source else _SOURCES:
        if name in curves:
            q, s = np.array(curves[name]).T
            return StructureFactor(q * _NM_TO_ANGSTROM, s)
    raise KeyError(
        f"no {series} curve for {protein} at {c_mM} mM in {source or _SOURCES}"
    )


def digitized_intensity(protein, c_mM=None, panel=None):
    """Concentration-normalized SAXS intensity from draft Fig. 3.

    Parameters
    ----------
    protein
        ``"BPTI"``, ``"Mb"`` or ``"IFABP"``.
    c_mM
        Protein concentration as in Table 2, or None for the apparent form factor (AFF).
    panel
        ``"main"`` (linear, q ≤ 3 nm⁻¹), ``"inset"`` (log, to 3.6-4.6 nm⁻¹, ~0.2 %
        precision) or None for the main panel extended by the inset beyond it.

    Returns
    -------
    tuple of numpy.ndarray
        q (Å⁻¹) and I(q)/C_P (arbitrary units per mM).
    """
    by_panel = {"main": [], "inset": []}
    for row in _rows(
        DIGITIZED / "intensities.csv", protein, c_mM, "experiment" if c_mM else "aff"
    ):
        by_panel[row["panel"]].append((float(row["q_per_nm"]), float(row["I_per_mM"])))
    if panel:
        points = by_panel[panel]
    else:
        q_main = max(q for q, _ in by_panel["main"])
        points = by_panel["main"] + [p for p in by_panel["inset"] if p[0] > q_main]
    if not points:
        raise KeyError(f"no Fig. 3 curve for {protein} at {c_mM} mM")
    q, i = np.array(points).T
    return q * _NM_TO_ANGSTROM, i


def _rows(path, protein, c_mM, series):
    with path.open(encoding="utf-8") as f:
        for row in csv.DictReader(f):
            same_c = (
                (not row["c_mM"])
                if c_mM is None
                else (bool(row["c_mM"]) and _close(float(row["c_mM"]), c_mM))
            )
            if row["protein"] == protein and row["series"] == series and same_c:
                yield row


def simulation(c_mM, cutoff=5, epsilon=0.05):
    """Load a run from the cutoff x LJ-strength sweep.

    Parameters
    ----------
    c_mM
        Protein concentration: 1.50, 6.12 or 15.5 mM.
    cutoff
        Pair-potential cutoff in Debye lengths (3, 4 or 5).
    epsilon
        LJ well depth, kT.
    """
    runs = [
        stem
        for (c, cut, eps), stem in _sweep().items()
        if _close(c, c_mM) and cut == cutoff and _close(eps, epsilon, rel=1e-9)
    ]
    if not runs:
        raise FileNotFoundError(f"no run at {c_mM} mM, cut{cutoff}, eps{epsilon}")
    stem = runs[0]

    def file(suffix):
        return stem.with_name(stem.name + suffix)

    if file(".debyer").exists():
        sq = _structure_factor(file(".debyer"), _NM_TO_ANGSTROM)
        source = "trajectory (Debyer)"
    else:
        sq = _structure_factor(file(".debye"))
        source = "on the fly (Faunus)"
    r, g = np.loadtxt(file(".rdf"), unpack=True, comments="#")
    return Simulation(
        structure_factor=sq,
        structure_factor_source=source,
        rdf=(r, g),
        charge=_average_charge(file(".out.gz")),
        settings=_settings(file(".input")),
    )


_RUN_NAME = re.compile(r"pH4\.1-N500-Cp([\d.]+)-cut(\d+)-eps([\d.]+)\.out\.gz")


def _sweep():
    """Map (c in mM, cutoff, epsilon) to each run's path stem, from the file names."""
    runs = {}
    for path in _SWEEP.glob("*.out.gz"):
        if match := _RUN_NAME.fullmatch(path.name):
            key = (float(match[1]) * 1e3, int(match[2]), float(match[3]))
            runs[key] = path.with_name(path.name.removesuffix(".out.gz"))
    return runs


def _structure_factor(path, q_scale=1.0):
    q, s = np.loadtxt(path, unpack=True, comments="#")
    return StructureFactor(q * q_scale, s)


def _close(a, b, rel=0.01):
    # Concentrations are rounded differently in tables and file names.
    return math.isclose(a, b, rel_tol=rel)


def _average_charge(path):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        lines = f.read().splitlines()
    header = max(i for i, line in enumerate(lines) if "⟨Z⟩" in line)
    return float(lines[header + 1].split()[1])


def _settings(path):
    settings = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        words = line.split("#")[0].split()
        if len(words) >= 2:
            settings[words[0]] = words[1]
    return settings


def hsy_fluid(protein, c_mM, charge=None, temperature=293.15):
    """HSY sphere for a sample, with the paper's unfitted parameters.

    σ from the protein volume, φ from Table 1, Z from Table 2 (the simulated
    valency), and κ⁻¹ from eq S11 with Table 1's salt. 293 K as in the simulations.

    Parameters
    ----------
    protein
        ``"BPTI"``, ``"Mb"`` or ``"IFABP"``.
    c_mM
        Protein concentration, mM, as in Table 2.
    charge
        Replaces Z in the Yukawa coupling only; counterions still screen as for Table 2's Z.
    """
    sample = _row("table1_saxs_samples.csv", protein, c_mM)
    simulated = _row("table2_simulations.csv", protein, c_mM)
    sphere = _row("hsy_spheres.csv", protein)
    diameter = float(sphere["diameter_nm"]) * 10
    phi = float(sample["phi_percent"]) / 100
    z = float(simulated["Z"])
    lb = bjerrum_length(temperature)
    salt = float(sample["c_salt_mM"]) * 1e-3 * _PER_MOLAR
    return HsyFluid(
        diameter=diameter,
        volume_fraction=phi,
        charge=z if charge is None else charge,
        debye_length=debye_length(diameter, phi, z, lb, salt),
        bjerrum_length=lb,
    )


def _row(table, protein, c_mM=None):
    with (_CONDITIONS / table).open(encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if row["protein"] == protein and (
                c_mM is None or _close(float(row["c_mM"]), c_mM)
            ):
                return row
    raise KeyError(f"{protein} at {c_mM} mM not in {table}")
