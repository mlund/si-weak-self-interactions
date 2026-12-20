import os

import numpy as np
import pytest

from hsy_saxs.io import (
    DIGITIZED,
    DRAFT_PDF,
    digitized,
    digitized_intensity,
    experiment,
    hsy_fluid,
)

S1_SAMPLES = [
    ("Mb", 0.480),
    ("Mb", 1.65),
    ("IFABP", 1.00),
    ("IFABP", 2.00),
    ("IFABP", 4.00),
]
BPTI = [1.50, 6.12, 15.5]
HIGHEST = [("BPTI", 15.5), ("Mb", 1.65), ("IFABP", 4.00)]  # Fig. 5


def rms(a, b):
    return np.sqrt(np.mean((np.asarray(a) - np.asarray(b)) ** 2))


@pytest.mark.parametrize(("protein", "c_mM"), S1_SAMPLES)
def test_si_hsy_curve_matches_hsy_model(protein, c_mM):
    # Independent check on the S1 calibration: a log y-axis would miss by ~0.02.
    sq = digitized(protein, c_mM, "hsy")
    assert rms(sq.s, hsy_fluid(protein, c_mM).structure_factor(sq.q)) < 1e-3


@pytest.mark.parametrize("c_mM", BPTI)
def test_draft_bpti_saxs_matches_original_files(c_mM):
    # Checks the draft Fig. 4 calibration against data we hold, and shows the
    # paper divided by the dilute-sample form factor, not CRYSOL's.
    sq = digitized("BPTI", c_mM, "experiment", source="draft Fig. 4")
    original = experiment(c_mM, "smooth_5")
    # drawn points sit on the file's q grid; noise rules out interpolating
    nearest = np.abs(original.q[:, None] - sq.q).argmin(axis=0)
    assert np.abs(original.q[nearest] - sq.q).max() < 2e-5
    assert rms(sq.s, original.s[nearest]) < 2e-4


@pytest.mark.parametrize(("protein", "c_mM"), S1_SAMPLES)
@pytest.mark.parametrize("series", ["experiment", "cgsb"])
def test_draft_and_published_si_agree(protein, c_mM, series):
    draft = digitized(protein, c_mM, series, source="draft Fig. 4")
    published = digitized(protein, c_mM, series, source="SI Fig. S1")
    np.testing.assert_allclose(draft.q, published.q, atol=1e-5)
    np.testing.assert_allclose(draft.s, published.s, atol=2e-4)


@pytest.mark.parametrize(("protein", "c_mM"), HIGHEST)
def test_fig5_cgsb_agrees_with_fig4_and_s1(protein, c_mM):
    # Same runs plotted in a differently placed frame: checks Fig. 5's calibration.
    fig5 = digitized(protein, c_mM, "cgsb", source="draft Fig. 5")
    default = digitized(protein, c_mM, "cgsb")
    assert rms(fig5.s, np.interp(fig5.q, default.q, default.s)) < 2e-4


@pytest.mark.parametrize(("protein", "c_mM"), HIGHEST)
def test_fig5_has_cgsb_with_vdw_attraction(protein, c_mM):
    sq = digitized(protein, c_mM, "cgsb_eps0.05")
    assert len(sq.q) == 51
    assert sq.q.min() == pytest.approx(0.05, abs=1e-4)  # 0.5 nm⁻¹


def test_fig5_has_bpti_with_fixed_charges():
    sq = digitized("BPTI", 15.5, "cgsb_fixed_charge")
    # circles every 0.1 nm⁻¹ from 0.5 to 3
    np.testing.assert_allclose(sq.q, np.linspace(0.05, 0.3, 26), atol=2e-5)


@pytest.mark.parametrize(
    ("protein", "c_mM"), [*S1_SAMPLES, *[("BPTI", c) for c in BPTI], ("Mb", None)]
)
def test_intensity_insets_agree_with_main_panels(protein, c_mM):
    # Linear main panel and log inset are calibrated independently.
    main = digitized_intensity(protein, c_mM, panel="main")
    inset = digitized_intensity(protein, c_mM, panel="inset")
    q = inset[0][(inset[0] > 0.05) & (inset[0] < 0.28)]
    ratio = np.interp(q, *inset) / np.interp(q, *main)
    assert np.median(np.abs(ratio - 1)) < 0.01


def test_intensity_extends_beyond_main_panel():
    q, i = digitized_intensity("IFABP", 4.00)
    assert q.max() > 0.45  # inset reaches 4.6 nm⁻¹
    assert (np.diff(q) > 0).all()


@pytest.mark.parametrize("c_mM", BPTI)
def test_bpti_intensity_over_aff_is_structure_factor(c_mM):
    # Fig. 3 / AFF reproduces the original S(q) up to the AFF's plotted scale.
    q, i = digitized_intensity("BPTI", c_mM, panel="main")
    qa, aff = digitized_intensity("BPTI", None, panel="main")
    original = experiment(c_mM)
    keep = (original.q > 0.03) & (original.q < 0.19)
    ratio = (
        np.interp(original.q[keep], q, i)
        / np.interp(original.q[keep], qa, aff)
        / original.s[keep]
    )
    assert np.std(ratio) < 0.01
    assert np.median(ratio) == pytest.approx(1, abs=0.02)


def test_missing_curve_raises():
    with pytest.raises(KeyError, match="hsy"):
        digitized("BPTI", 15.5, "hsy")


def _regenerated(pdf, source, tmp_path):
    from hsy_saxs.digitize import extract, write_csvs

    write_csvs(extract(**{source.lower(): pdf}), tmp_path)
    return tmp_path


def _committed_lines(name, source):
    lines = (DIGITIZED / name).read_text(encoding="utf-8").splitlines()
    return [lines[0], *(line for line in lines[1:] if line.startswith(source))]


@pytest.mark.parametrize(
    ("source", "pdf"),
    [("draft", DRAFT_PDF), ("SI", os.environ.get("HSY_SI_PDF"))],
)
def test_extraction_reproduces_committed_csvs(source, pdf, tmp_path):
    # The published SI PDF is not redistributed: set HSY_SI_PDF to check its rows.
    if not pdf:
        pytest.skip("set HSY_SI_PDF to the SI PDF")
    pytest.importorskip("pymupdf", reason="uv sync --group figure")
    out = _regenerated(pdf, source, tmp_path)
    for name in ("structure_factors.csv", "intensities.csv"):
        fresh = (out / name).read_text(encoding="utf-8").splitlines()
        assert fresh == _committed_lines(name, source)
