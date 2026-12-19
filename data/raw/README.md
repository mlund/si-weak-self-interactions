# Data

Original files from 2010–2014, archived verbatim except that large logs are gzipped
(`*.out.gz`, `*.eq.gz`). Code never writes here.

## `conditions/`: tables from the published paper

Transcribed from Kaieda et al. (2014). These are the inputs to the HSY model (`hsy_saxs.io.hsy_fluid`).

| File | Source | Columns |
|---|---|---|
| `table1_saxs_samples.csv` | Table 1 | protein, w (mg/mL), C_P (mM), φ_P (%), pH, Z_P from pKa values (e), C_salt (mM) |
| `table2_simulations.csv` | Table 2 | protein, PDB, residues, pH, C_P (mM), simulated ⟨Z_P⟩ (e), κ⁻¹ (nm), cutoff r_C κ |
| `hsy_spheres.csv` | p. 10114 | protein, HSY diameter σ_P (nm), protein volume V_P (nm³) |

## `experimental/bpti/`: SAXS structure factors

BPTI in Milli-Q water at pH 4.0–4.1 without added salt, measured at MAX-lab beamline I911-4 by
S. Kaieda, T. S. Plivelic and B. Halle. These are the processed S(q) files as handed over by B. Halle.

- `bpti_sol_sq_<w>_<treatment>.tbl`: two columns, q (nm⁻¹) and S(q). `<w>` is the nominal
  concentration in mg/mL: 10, 40 and 101 (Table 1: 9.75, 39.9 and 101 mg/mL; 1.50, 6.12 and 15.5 mM).
- `<treatment>` is the form factor that I(q) was divided by: `smooth_5` uses the smoothed
  dilute-sample measurement, and `crysol_3` uses the form factor computed by CRYSOL from the crystal structure.
- `*.eps`: the original overview plots of both sets.

Noise exceeds any deviation from S = 1 above q ≈ 2 nm⁻¹. The SAXS data for Mb and IFABP were not preserved.

## `structures/`

- `1BPI.pdb`, `1wla.pdb`, `1ifc.pdb`: crystal structures of BPTI, myoglobin (Mb) and IFABP from the PDB.
- `*.aam`: Faunus residue-level coarse-grained models. After a count line, each line has the
  residue name, number, x, y, z (Å), charge (e), molar mass (g/mol) and radius (Å).
  `bpti.aam` is the CGSB model of BPTI (58 residues plus termini). `sphere.aam` is BPTI as one
  charged sphere, and `twobody.aam` is a two-body test input.

## `simulations/bpti/`: Monte Carlo of the CGSB model

Faunus (2013) NVT Monte Carlo of 500 rigid BPTI molecules at pH 4.1 and 293 K with fluctuating
charges and no salt. Screening comes from the counterions only. Input keywords are in each `*.input`;
`manybody.json` holds the titration processes and residue parameters.

- `sweep/`: the cluster sweep over concentration (`Cp` in mol/L: 0.001496, 0.006122 and 0.0155),
  cutoff (`cut`, 3–5 Debye lengths) and LJ well depth (`eps`, 0.0125–1.0 kT). Per run:
  - `.input`: Faunus input.
  - `.out.gz`: log, ending with ⟨Z⟩ under "Analysis: Multipole".
  - `.debye`: S(q) computed during the run, q in Å⁻¹.
  - `.debyer`: S(q) from the saved trajectory by Debyer (`xyz2debye.sh`), q in nm⁻¹; only for cut5-eps0.05.
  - `.rdf`: mass-centre g(r), r in Å. Unnormalized: Faunus of that time wrote it up to a constant.
  - `.energy`: energy vs. step.
  - `.eq.gz`: titration state.

  `manybody.sh` is the run script. `slurm-*`, `mpi*.stdout` and `overview.*` are job logs and a
  quick-look plot. `debye.dat`, `energy.dat` and `rdf_p2p.dat` are the last run's unrenamed outputs.
- `run1/`, `run3-3Debyelen/`, `run4-4Debyelen/`, `cut3/`: earlier workstation runs, with the same file types.
- `README`: the original note on experimental conditions. `run.sh` is a two-body test script.
  `virial.py` (Python 2, 2010) turns g(r) into w(r) and B₂ by fitting a Debye–Hückel tail, and
  `wofr.dat` is its output from a run that was not preserved. `scale.dat` is undocumented.

Not preserved: the ε = 0.005 kT runs behind the paper's main CGSB curves, and all Mb and IFABP
simulations. The paper's ε = 0.05 kT comparison (Fig. 4b) corresponds to `sweep/*cut5-eps0.05*`.
Trajectories (`*.cm.xyz`, ~0.8 GB), restart states and final configurations were left out.
