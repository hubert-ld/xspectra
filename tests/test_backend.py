import numpy as np
import pytest

from xspectra import _backend, simulation as sim, utils

pytestmark = pytest.mark.skipif(_backend.core is None, reason="xspectra_core non installé")

W = np.linspace(332.3, 341.6, 1024)


def _both(f):
    _backend.set_backend("numpy"); a = f()
    _backend.set_backend("rust"); b = f()
    return a, b


@pytest.mark.parametrize("shape,width", [(sim.gaussian, 0.08), (sim.lorentzian, 0.05), (sim.voigt, 0.08),
                                         (sim.creneau, 0.2), (sim.trapzezoidal, 0.2)])
def test_rust_matches_numpy_all_shapes(shape, width):
    a, b = _both(lambda: sim.get_whole_spectrum(W, T_rot=380, T_vib=4000, sigma_exp=width, shape=shape))
    np.testing.assert_allclose(a, b, atol=1e-11)


def test_rust_line_list_matches_numpy():
    v = tuple((x, y) for x in range(5) for y in range(5))
    py = sim.get_line_list(v, 60)
    rs = sim._rust_line_list(v, 60, (0,), 1)
    np.testing.assert_allclose(rs.wavelength, py["wavelength"], rtol=1e-14)
    np.testing.assert_allclose(rs.amplitude, py["amplitude"], rtol=1e-12)
    np.testing.assert_allclose(rs.intensities(400, 3000), sim.line_intensities(py, 400, 3000), rtol=1e-12)


def test_rust_fit_matches_numpy_fit():
    rng = np.random.default_rng(1)
    s = sim.get_whole_spectrum(1.0003 * W + 0.08, T_rot=380, T_vib=4000, sigma_exp=0.08) + rng.normal(0, 0.01, len(W))
    kw = dict(T_vib=1500, elargissement=0.1, w_decalage=0.1, T_rot_range=(100, 1200), T_vib_range=(500, 8000),
              elargissement_range=(0.05, 0.12), w_decalage_range=(-2, 2), w_scale_range=(0.999, 1.001),
              modelisation_spectrum_function=sim.get_whole_spectrum, nb_steps=4)
    a, b = _both(lambda: utils.get_best_fit(W, s, **kw))
    np.testing.assert_allclose(a, b, rtol=1e-6)


def test_custom_shape_falls_back_to_numpy():
    _backend.set_backend("rust")
    custom = lambda x, mu, s: np.exp(-np.abs(x - mu) / s)
    out = sim.get_spectrum(W, T_rot=300, sigma_exp=0.05, shape=custom)
    assert out.max() == pytest.approx(1.0)


def test_spectra_batch():
    lines = sim._rust_line_list(((0, 0),), 60, (0,), 1)
    params = np.array([[2000, 300, 0.08, 0.0, 1.0], [2000, 500, 0.06, 0.1, 1.0]])
    out = lines.spectra(W, params)
    _backend.set_backend("numpy")
    ref = np.stack([sim.get_spectrum(W + p[3], T_vib=p[0], T_rot=p[1], sigma_exp=p[2]) for p in params])
    np.testing.assert_allclose(out, ref, atol=1e-11)


def test_non_contiguous_inputs():
    data = np.stack([W, sim.get_whole_spectrum(W, T_rot=350, T_vib=3000, sigma_exp=0.08)], axis=1)
    w, s = data[:, 0], data[:, 1]  # vues non contiguës
    assert not w.flags["C_CONTIGUOUS"]
    a, b = _both(lambda: sim.get_whole_spectrum(w, T_rot=350, T_vib=3000, sigma_exp=0.08))
    np.testing.assert_allclose(a, b, atol=1e-11)
    lines = sim._rust_line_list(((0, 0),), 60, (0,), 1)
    lines.fit(w, s, [2000, 300, 0.1, 0, 1], [None, (100, 1200), None, None, None], nb_steps=1)
