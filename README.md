[![CC BY 4.0][cc-by-shield]][cc-by] [![MIT][mit-shield]](LICENSE)

[cc-by]: http://creativecommons.org/licenses/by/4.0/
[cc-by-shield]: https://img.shields.io/badge/Data-CC%20BY%204.0-lightgrey.svg
[mit-shield]: https://img.shields.io/badge/Code-MIT-blue.svg

# Weak self-interactions of globular proteins: data and code

Supporting information for

> S. Kaieda, M. Lund, T. S. Plivelic and B. Halle, *Weak Self-Interactions of Globular Proteins
> Studied by Small-Angle X-ray Scattering and Structure-Based Modeling*,
> J. Phys. Chem. B **118**, 10111–10119 (2014). <https://doi.org/10.1021/jp505809v>

The article's own Supporting Information, which gives the PY and HSY equations, is available from
the publisher and on [figshare](https://figshare.com/articles/journal_contribution/Weak_Self_Interactions_of_Globular_Proteins_Studied_by_Small_Angle_X_ray_Scattering_and_Structure_Based_Modeling/2038623).

## Contents

- `data/raw/`: the experimental BPTI structure factors, the coarse-grained structures, the
  Monte Carlo inputs and outputs, the paper's tables as CSV, and curves read back from vector
  figures (SI Fig. S1 and an early manuscript draft): Mb and IFABP S(q), SAXS intensities, and the
  paper's CGSB results. See [`data/raw/README.md`](data/raw/README.md) for origin, formats, units
  and what was not preserved.
- `data/raw/draft-manuscript/jpcb2014-draft.pdf`: **an early, unreviewed draft of the paper**, made
  before submission. It is not the published article; it is included only as the source of the
  digitized curves.
- `src/hsy_saxs/`: the Python code.
  - `hsy.py` gives S(q) of the hard-sphere Yukawa fluid in the MPB-RMSA (SI eqs S5–S42), with
    eq S11 screening from salt plus counterions.
  - `io.py` reads the data with q in Å⁻¹ and builds the paper's unfitted HSY sphere for each sample.
  - `digitize.py` reads curves back from the vector figures of the SI and the draft.
- `tests/`: pytest. The HSY code matches an independent Rust implementation
  ([duello](https://github.com/mlund/duello)) to 10⁻⁸ and reproduces the Percus–Yevick and
  linearized-MSA limits.
- `notebooks/01-structure-factors.ipynb` makes the figures in `figures/`: BPTI as in the paper's
  Fig. 6, Mb and IFABP as in Fig. S1, the intensities of Fig. 3 and the CGSB comparison of
  Fig. 5.

## HSY equations

The analytic MSA solution has several misprints in the literature. The code follows the corrected
forms listed in the paper's SI (p. S7–S8):

- the sign of W (eq S34), wrong in Cummings & Smith, Mol. Phys. 1979;
- the factor exp(k) in ω (eq S21), missing in Cummings & Smith, Chem. Phys. 1979;
- k, not b, in U and V (eq S18), misprinted in Heinen's thesis;
- K = γ e⁻ᵏ ≥ 0 (eq S32).

In the MPB step, the 1/(1−φ) of eq S37 cancels the √(1−φ) of eq S38, so k_mod is the plain eq S11 κσ.

The paper took κ⁻¹ from Table 2, which comes from the salt-free simulations. `hsy_fluid` instead
evaluates eq S11 at 293 K with Table 1's salt. For the salt-free samples the two agree to within
1–9 %, the spread coming from rounding of Z and λ_B. For Mb, eq S11 includes the salt from pH
adjustment, so κ⁻¹ is about half of Table 2's value.

## Running

Install [uv](https://docs.astral.sh/uv/), then

``` bash
uv sync
uv run pytest
uv run jupyter lab      # open notebooks/01-structure-factors.ipynb
```

`uv` installs the Python version in `.python-version` and the exact packages in `uv.lock`.

To regenerate `data/raw/digitized/` from the published SI PDF (page S12) and the draft, and
test it:

``` bash
uv run --group figure python -m hsy_saxs.digitize path/to/si.pdf
HSY_SI_PDF=path/to/si.pdf uv run --group figure pytest
```

Without `HSY_SI_PDF`, the tests still check the rows taken from the draft.

## Licenses

Code (`src/`, `tests/`, `notebooks/`) is under the [MIT license](LICENSE). Data, figures and
text are under [CC BY 4.0](LICENSE-DATA). Please cite the article above.

