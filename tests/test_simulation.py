import numpy as np
import pytest

from xspectra import simulation as sim
from reference import ref_spectrum, ref_spectrum_deg_free, ref_whole_spectrum

W_BAND = np.linspace(335.3, 338.0, 300)
W_WHOLE = np.linspace(332.3, 341.6, 1024)


@pytest.mark.parametrize("T_rot,T_vib,sigma", [(300, 300, 0.1), (450, 3000, 0.08), (1200, 8000, 0.05)])
@pytest.mark.parametrize("v1,v2", [(0, 0), (1, 1)])
def test_get_spectrum_matches_reference(v1, v2, T_rot, T_vib, sigma):
    w = W_BAND - 3.5 * (v1 > 0)
    got = sim.get_spectrum(w, v1=v1, v2=v2, T_el=1000, T_rot=T_rot, T_vib=T_vib, sigma_exp=sigma)
    exp = ref_spectrum(w, v1=v1, v2=v2, T_el=1000, T_rot=T_rot, T_vib=T_vib, sigma_exp=sigma)
    np.testing.assert_allclose(got, exp, atol=1e-11)


@pytest.mark.parametrize("shape,width", [(sim.lorentzian, 0.05), (sim.creneau, 0.2), (sim.trapzezoidal, 0.2)])
def test_other_shapes_match_reference(shape, width):
    got = sim.get_spectrum(W_BAND, T_rot=400, sigma_exp=width, shape=shape)
    exp = ref_spectrum(W_BAND, T_rot=400, sigma_exp=width, shape=shape)
    np.testing.assert_allclose(got, exp, atol=1e-11)


def test_deg_free_matches_reference():
    got = sim.get_spectrum_deg_free(W_BAND, T_rot=400, sigma_exp=0.05, nb_rot_levels=40)
    exp = ref_spectrum_deg_free(W_BAND, T_rot=400, sigma_exp=0.05, nb_rot_levels=40)
    np.testing.assert_allclose(got, exp, atol=1e-11)


@pytest.mark.parametrize("T_vib", [1500, 5000])
def test_whole_spectrum_matches_reference(T_vib):
    got = sim.get_whole_spectrum(W_WHOLE, nb_vib_levels=5, T_rot=350, T_vib=T_vib, sigma_exp=0.08)
    exp = ref_whole_spectrum(W_WHOLE, nb_vib_levels=5, T_rot=350, T_vib=T_vib, sigma_exp=0.08)
    np.testing.assert_allclose(got, exp, atol=1e-11)


def test_whole_spectrum_relative_addition_is_close():
    exact = sim.get_whole_spectrum(W_WHOLE, T_rot=350, T_vib=3000, sigma_exp=0.08)
    approx = sim.get_whole_spectrum(W_WHOLE, T_rot=350, T_vib=3000, sigma_exp=0.08, relative_addition=12)
    assert np.abs(exact - approx).max() < 1e-2


def test_low_temperatures_do_not_underflow():
    # L'ancien code renvoyait un spectre nul (exp(-E/kT) -> 0) à basse température
    s = sim.get_spectrum(W_BAND, T_el=50, T_rot=30, T_vib=100)
    assert np.isfinite(s).all() and s.max() == pytest.approx(1.0)


def test_line_list_is_cached_and_read_only():
    a = sim.get_line_list(((0, 0),), 60)
    assert sim.get_line_list(((0, 0),), 60) is a
    with pytest.raises(ValueError):
        a["wavelength"][0] = 0.0
    # tête de bande (0,0) vers 337 nm
    assert 336.5 < a["wavelength"].max() < 337.5
