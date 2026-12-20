# Data

Original files from 2010–2014 and an early manuscript draft, archived verbatim except that large
logs are gzipped
(`*.out.gz`, `*.eq.gz`). Code never writes here, except `hsy_saxs.digitize`, which regenerates
`digitized/`.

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

Noise exceeds any deviation from S = 1 above q ≈ 2 nm⁻¹. The SAXS data for Mb and IFABP were not
preserved; see `digitized/`.

## `draft-manuscript/`: an early draft of the paper

> **`jpcb2014-draft.pdf` is an early, unreviewed draft** of the manuscript (pdfLaTeX, 11 June 2014),
> made before submission. It is **not** the published article: text, figure styles and possibly
> numbers changed in peer review. Cite and read the published paper; this file is here only
> because its figures are vector graphics that hold data lost elsewhere (`digitized/`).

Where draft and published figures overlap, the curves agree to 10⁻⁴ (tests), but the draft's
legends differ: its Fig. 4 shows CGSB as dashed and the hard-sphere model as dotted curves.

## `digitized/`: curves read back from vector figures

The published SI Fig. S1 (page S12) and the draft's Figs. 3–5 are vector graphics, so their points
are the plots' own coordinates, not traced by eye. `hsy_saxs.digitize` regenerates both files from
the two PDFs. The published SI PDF is not redistributed (get it from the publisher or figshare, see
the top-level README); without it, only the draft rows can be regenerated.

Each row names its `source`: `SI Fig. S1`, `draft Fig. 3`, `draft Fig. 4` or `draft Fig. 5`.
`c_mM` is the protein concentration as in Table 2; q is `q_per_nm` (nm⁻¹).

`structure_factors.csv`: `source, protein, c_mM, series, q_per_nm, S`. Series:

- `experiment`: SAXS S(q), q < 2 nm⁻¹, on the measurement's uniform q grid (Δq = 0.0030 nm⁻¹ for
  BPTI, 0.0031 for Mb, 0.0037 for IFABP). Mb and IFABP from SI Fig. S1 (also in draft Fig. 4); BPTI
  from draft Fig. 4, which matches `experimental/bpti/*smooth_5.tbl` to 5×10⁻⁵, not `crysol_3`: the
  paper divided I(q) by the dilute-sample apparent form factor (AFF). About 2–8 % of the grid points
  are missing, singly and spread along each curve. They were lost when plotting: the BPTI files
  have them, and they are not on the line between their neighbours, so interpolating across a gap
  is good to about 10⁻³ only.
- `cgsb`: CGSB model without vdW attraction (LJ depth ε = 0.005 kT), q = 0.5–3 nm⁻¹ in steps of 0.05.
  The paper's main simulation results; the runs themselves were not preserved.
- `cgsb_eps0.05`: CGSB with vdW attraction (ε = 0.05 kT), highest concentrations only (draft Fig. 5).
- `cgsb_fixed_charge`: BPTI at 15.5 mM with fixed charges, ε = 0.005 kT, every 0.1 nm⁻¹ (draft Fig. 5).
- `hsy`: the paper's HSY curves for Mb and IFABP (SI Fig. S1). `hsy_saxs.io.hsy_fluid` reproduces
  them to 2×10⁻⁴ (tests), which confirms the calibration: the y-axis labels only 0.5 and 1.0.
- `hard_sphere`: the hard-sphere model of draft Fig. 4.

Precision is about 10⁻⁴ in q and S. A few values lie just beyond a plot frame and are kept; values
further out were not drawn.

`intensities.csv`: `source, protein, c_mM, series, panel, q_per_nm, I_per_mM`, from draft Fig. 3.
`I_per_mM` is I(q)/C_P in arbitrary units per mM. `series` is `experiment` or `aff` (the apparent
form factor, empty `c_mM`). `panel` is `main` (linear, q ≤ 3 nm⁻¹, precision ~10⁻⁴ of full
scale) or `inset` (log, up to 3.6, 3.7 and 4.6 nm⁻¹ for BPTI, Mb and IFABP; ~0.2 % precision).
Dividing BPTI's I/C_P by the AFF reproduces the `.tbl` S(q) times 0.992, so the plotted AFF
carries a scale factor of about 1 %. This is the only surviving record of the Mb and IFABP intensities.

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
simulations (their S(q) is in `digitized/`). The paper's ε = 0.05 kT comparison (Fig. 4b) corresponds
to `sweep/*cut5-eps0.05*`; the ε = 0.05 kT BPTI curve of draft Fig. 5 is close to its on-the-fly
`.debye` S(q) but not identical (RMS 0.006).
Trajectories (`*.cm.xyz`, ~0.8 GB), restart states and final configurations were left out.
