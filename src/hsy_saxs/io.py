"""Readers for the BPTI SAXS and Monte Carlo data in ``data/raw``.

Every structure factor comes back with q in Å⁻¹, whatever its file used.
"""

import csv
import gzip
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from hsy_saxs.hsy import HsyFluid, bjerrum_length, debye_length

DATA = Path(__file__).resolve().parents[2] / "data" / "raw"
_EXPERIMENT = DATA / "experimental" / "bpti"
_SWEEP = DATA / "simulations" / "bpti" / "sweep"
_CONDITIONS = DATA / "conditions"
_NM_TO_ANGSTROM = 0.1  # q in nm⁻¹ -> Å⁻¹
_PER_MOLAR = 6.02214076e23 / 1e27  # Å⁻³ per mol/L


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
    rdf
        (r in Å, g) of protein mass centres, unnormalized as Faunus wrote it.
    charge
        Average net charge ⟨Z⟩, e.
    settings
        Faunus input keywords, as strings.
    """

    structure_factor: StructureFactor
    rdf: tuple[np.ndarray, np.ndarray]
    charge: float
    settings: dict[str, str]


def experiment(mg_per_ml, treatment="smooth_5"):
    """SAXS structure factor of BPTI at pH 4.0-4.1 without salt.

    Parameters
    ----------
    mg_per_ml
        Nominal concentration in the file name: 10, 40 or 101 (Table 1: 9.75, 39.9, 101).
    treatment
        Form factor used to divide I(q): ``"smooth_5"`` (smoothed dilute
        measurement) or ``"crysol_3"`` (computed by CRYSOL from the crystal structure).
    """
    path = _EXPERIMENT / f"bpti_sol_sq_{mg_per_ml}_{treatment}.tbl"
    if not path.exists():
        raise FileNotFoundError(f"{path.name}: available are 10, 40, 101 mg/mL")
    q, s = np.loadtxt(path, unpack=True)
    return StructureFactor(q * _NM_TO_ANGSTROM, s)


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
    stem = _SWEEP / f"pH4.1-N500-Cp{_molar(c_mM)}-cut{cutoff}-eps{epsilon}"
    out = stem.with_name(stem.name + ".out.gz")
    if not out.exists():
        raise FileNotFoundError(f"no run {stem.name}")
    debyer = stem.with_name(stem.name + ".debyer")
    if debyer.exists():
        q, s = np.loadtxt(debyer, unpack=True, comments="#")
        sq = StructureFactor(q * _NM_TO_ANGSTROM, s)
    else:
        sq = StructureFactor(
            *np.loadtxt(stem.with_name(stem.name + ".debye"), unpack=True)
        )
    rdf = np.loadtxt(stem.with_name(stem.name + ".rdf"), unpack=True, comments="#")
    return Simulation(
        structure_factor=sq,
        rdf=(rdf[0], rdf[1]),
        charge=_average_charge(out),
        settings=_settings(stem.with_name(stem.name + ".input")),
    )


def _molar(c_mM):
    # File names carry mol/L as written by the run script.
    names = {1.50: "0.001496", 6.12: "0.006122", 15.5: "0.0155"}
    for value, name in names.items():
        if abs(c_mM - value) < 0.05 * value:
            return name
    raise FileNotFoundError(
        f"no runs at {c_mM} mM; available are {', '.join(map(str, names))}"
    )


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
                c_mM is None or abs(float(row["c_mM"]) - c_mM) < 0.01 * c_mM
            ):
                return row
    raise KeyError(f"{protein} at {c_mM} mM not in {table}")
