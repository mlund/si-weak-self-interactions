import csv

import pytest

from hsy_saxs.io import DATA, experiment, hsy_fluid, simulation


def test_experiment_is_returned_in_inverse_angstrom():
    sq = experiment(15.5)
    # first row of bpti_sol_sq_101_smooth_5.tbl: 0.0591850 nm^-1
    assert sq.q[0] == pytest.approx(0.00591850)
    assert sq.s[0] == pytest.approx(-1.4158997e-01)
    assert len(sq.q) == len(sq.s) == 1200


def test_experiment_offers_both_form_factor_treatments():
    smooth, crysol = experiment(6.12, "smooth_5"), experiment(6.12, "crysol_3")
    assert len(smooth.q) == len(crysol.q)
    assert (smooth.s != crysol.s).any()


def test_sample_without_saxs_file_raises():
    # Table 1 lists 0.305 mM (1.99 mg/mL), but its S(q) was not preserved.
    with pytest.raises(FileNotFoundError, match="1.99 mg/mL"):
        experiment(0.305)


def test_simulation_reports_charge_and_structure_factor():
    run = simulation(15.5, cutoff=5, epsilon=0.05)
    # <Z> from the run's .out, cf. Table 2 (+7.0)
    assert run.charge == pytest.approx(6.90483)
    # trajectory S(q) (Debyer, nm^-1): 2.99836 -> 0.999449
    i = abs(run.structure_factor.q - 0.299836).argmin()
    assert run.structure_factor.s[i] == pytest.approx(0.999449)
    assert run.settings["lj_eps"] == "0.05"
    assert run.structure_factor_source == "trajectory (Debyer)"


def test_simulation_without_trajectory_s_uses_faunus_on_the_fly_s():
    run = simulation(1.50, cutoff=3, epsilon=0.025)
    assert run.structure_factor.q[0] == pytest.approx(0.05)
    assert run.structure_factor_source == "on the fly (Faunus)"


def test_simulation_matches_numbers_not_spelling():
    # File name says eps1.0
    assert simulation(15.5, cutoff=5, epsilon=1).settings["lj_eps"] == "1.0"


def test_simulation_pair_correlation_is_raw_faunus_histogram():
    # Old Faunus wrote g(r) up to an unknown factor; virial fits it away.
    r, g = simulation(6.12, cutoff=4, epsilon=0.05).rdf
    assert r[:2] == pytest.approx([16.5, 17.0])
    assert g[1] == pytest.approx(1.774474979e-13)


def test_missing_simulation_raises():
    with pytest.raises(FileNotFoundError):
        simulation(15.5, cutoff=5, epsilon=0.005)


def test_hsy_fluid_takes_the_paper_parameters():
    fluid = hsy_fluid("BPTI", 15.5)
    assert fluid.diameter == pytest.approx(24.6)  # paper p. 10114
    assert fluid.volume_fraction == pytest.approx(0.0727)  # Table 1
    assert fluid.charge == pytest.approx(7.0)  # Table 2
    # Run input: ionic strength 0.05425 M from counterions, kappa^-1 = 3.04/sqrt(I) Å
    assert fluid.debye_length == pytest.approx(3.04 / 0.05425**0.5, rel=0.01)


def test_salt_free_debye_lengths_agree_with_table_2():
    path = DATA / "conditions" / "table2_simulations.csv"
    with path.open(encoding="utf-8") as f:
        # Mb SAXS had salt
        rows = [r for r in csv.DictReader(f) if r["protein"] != "Mb"]
    for row in rows:
        fluid = hsy_fluid(row["protein"], float(row["c_mM"]))
        assert fluid.debye_length / 10 == pytest.approx(
            float(row["debye_length_nm"]), rel=0.1
        )


def test_salt_screens_myoglobin_more_than_in_the_salt_free_simulation():
    assert (
        hsy_fluid("Mb", 0.480).debye_length < 0.6 * 136
    )  # Table 2: 13.6 nm without salt


def test_charge_can_be_overridden():
    # Fig. 6b sets Z = +2; screening stays that of the real counterions.
    real, reduced = hsy_fluid("BPTI", 6.12), hsy_fluid("BPTI", 6.12, charge=2)
    assert reduced.charge == 2
    assert reduced.debye_length == real.debye_length
