import numpy as np
import pytest

from xspectra import simulation as sim, utils
from conftest import DATA


def test_golden_section_and_brent_find_minimum():
    f = lambda x: (x - 1.234) ** 2 + 3
    assert utils.trichotomy(f, -10, 10, tol=1e-6) == pytest.approx(1.234, abs=1e-5)
    assert utils.minimize_1d(f, -10, 10, tol=1e-6) == pytest.approx(1.234, abs=1e-5)


@pytest.fixture(scope="module")
def synthetic():
    w = np.linspace(335.3, 338.0, 300)
    truth = dict(T_rot=420.0, sigma_exp=0.075, w_decalage=0.12)
    s = sim.get_spectrum(w + truth["w_decalage"], T_rot=truth["T_rot"], T_vib=2000, sigma_exp=truth["sigma_exp"])
    rng = np.random.default_rng(0)
    return w, s + rng.normal(0, 0.005, len(w)), truth


def test_get_best_fit_recovers_parameters(synthetic):
    w, s, truth = synthetic
    score, T_vib, T_rot, sig, dec, scale = utils.get_best_fit(
        w, s, T_vib=2000, elargissement=0.1, w_decalage=0, T_rot_range=(100, 1200),
        elargissement_range=(0.05, 0.12), w_decalage_range=(-0.5, 0.5), nb_steps=5)
    assert T_rot == pytest.approx(truth["T_rot"], rel=0.03)
    assert sig == pytest.approx(truth["sigma_exp"], rel=0.03)
    assert dec == pytest.approx(truth["w_decalage"], abs=0.005)
    assert T_vib == 2000 and scale == 1


def test_fit_spectrum_recovers_parameters_with_uncertainties(synthetic):
    w, s, truth = synthetic
    res = utils.fit_spectrum(w, s, T_vib=2000, elargissement=0.1, w_decalage=0, T_rot_range=(100, 1200),
                             elargissement_range=(0.05, 0.12), w_decalage_range=(-0.5, 0.5))
    assert res["success"]
    for name, key in [("T_rot", "T_rot"), ("sigma_exp", "elargissement"), ("w_decalage", "w_decalage")]:
        err = res["uncertainties"][name]
        assert 0 < err
        assert abs(res[key] - truth[name]) < 5 * err + 1e-9


def test_r_branch_temperature_unchanged():
    d = utils.delete_background(np.loadtxt(DATA / "1.txt"))
    T, uT = utils.compute_Trot_with_branch(d[:, 0], d[:, 1])
    assert T == pytest.approx(302.4256575584769, rel=1e-9)
    assert uT == pytest.approx(13.880220216693077, rel=1e-6)


def test_cli_runs_on_example_folder(tmp_path, monkeypatch):
    from xspectra import bin as cli
    monkeypatch.setattr("sys.argv", ["xspectra", str(DATA), "-o", str(tmp_path), "--nb_steps", "2"])
    cli.main()
    import pandas as pd
    res = pd.read_csv(tmp_path / "results.csv")
    assert len(res) == 3
    assert (tmp_path / "1" / "spectrum_fit.png").exists()
