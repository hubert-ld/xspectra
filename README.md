# X-Spectra

X-Spectra is a Python library for the spectral analysis of nitrogen plasma. It simulates the second positive system of N₂ (C³Πu → B³Πg, band head at 337 nm), fits the simulation to measured spectra to obtain rotational and vibrational temperatures, and identifies atomic lamps from the NIST database.

[Version française plus bas](#x-spectra-fr).

## Features

- **Data processing**: load `.SPE` images, filter, cut, remove background, normalize.
- **Temperatures**: T_vib from the (0,0)/(1,1) peak ratio, T_rot from a Boltzmann plot of the R branch, or from a fit of the simulated spectrum (with uncertainties).
- **Simulation**: vectorized synthesis of the N₂ second positive system (P, Q, R branches, any set of vibrational bands, several line shapes).
- **Atomic lines**: query NIST and score candidate atoms against detected peaks.
- **Visualization** and a **command-line tool**.

## Installation

```bash
git clone https://github.com/hubert-ld/xspectra.git
cd xspectra
pip install -e ".[atom]"        # [atom] adds astropy/astroquery for NIST queries
```

Python ≥ 3.10. Run the tests with `pip install -e ".[dev]"` then `pytest`.

### Optional Rust core

The `rust/` folder contains `xspectra-core`, a Rust extension (PyO3) that computes the line list, synthesizes spectra and runs the whole coordinate-descent fit natively. It needs a Rust toolchain ([rustup](https://rustup.rs)):

```bash
pip install ./rust      # builds and installs xspectra-core
pip install -e .
```

xspectra uses it automatically when it is installed and falls back to numpy otherwise. Force a backend with `XSPECTRA_BACKEND=numpy|rust|auto` or `xspectra.set_backend("numpy")`; `xspectra.get_backend()` tells which one is active. Built-in line shapes (`gaussian`, `lorentzian`, `voigt`, `creneau`, `trapzezoidal`) and the built-in models (`get_spectrum`, `get_whole_spectrum`) go through Rust; custom shapes or models use numpy.

## Usage

See the notebooks in [`examples/`](examples) (`simulation`, `Temperature_analysis`, `atom_lights`) and the [documentation](docs.md).

```python
import numpy as np
import xspectra.simulation as sim
import xspectra.utils as utils

data = utils.delete_background(np.loadtxt("examples/data/temperature_analysis/1.txt"))
w, s = data[:, 0], data[:, 1]

res = utils.fit_spectrum(w, s, T_vib=1500, T_rot_range=(100, 1200), T_vib_range=(500, 8000),
                         elargissement_range=(0.05, 0.12), w_decalage_range=(-2, 2),
                         modelisation_spectrum_function=sim.get_whole_spectrum)
print(f"T_rot = {res['T_rot']:.0f} ± {res['uncertainties']['T_rot']:.0f} K")
```

## Simulation and fit

The simulated spectrum is fitted to the measured one by adjusting the rotational and vibrational temperatures, the line broadening and the wavelength calibration (shift and stretch). The distance between simulation and measurement is unimodal in each parameter:

<div align="center">
    <img src="./pictures/scores_fit_params.png" alt="scores_function" width="70%">
</div>

<div align="center">
    <img src="./pictures/fit_simulation.png" alt="fit" width="70%">
</div>

Two fitting routines are available:

- `get_best_fit`: coordinate descent, one bounded 1-D Brent search per parameter and per pass;
- `fit_spectrum`: a few coordinate-descent passes, then a joint least-squares refinement (`scipy.optimize.least_squares`) that accounts for correlations between parameters and returns 1σ uncertainties.

### Performance

The line list is computed once (vectorized, cached), and the line profiles are cached, so changing only the temperatures costs a single weighted sum. The Rust core also truncates fast-decaying profiles at ±8σ and runs the whole fit natively.

| Operation (1024-point spectrum, Apple Silicon) | v0.1 | numpy (v0.2) | Rust core |
| --- | ---: | ---: | ---: |
| `get_whole_spectrum`, new broadening | 9.6 ms | 0.72 ms | 0.07 ms |
| `get_whole_spectrum`, only temperatures change | 9.6 ms | 0.03 ms | 0.02 ms |
| R-band fit (`get_best_fit`, 3 parameters) | 0.45 s | 16 ms | 3 ms |
| 5-parameter fit with `get_whole_spectrum` | 9.8 s | 94 ms | 15 ms |
| `fit_spectrum` (joint least squares) | – | 116 ms | 20 ms |

Both backends match the v0.1 line-by-line implementation to 1e-11 (see `tests/`).

### Changes in fit results compared with v0.1

`get_best_fit` in v0.1 never fitted the broadening when `elargissement_range` was given (it tested `w_scale_range` instead), fitted T_rot and T_vib with the broadening forced to 0.1 nm, and left T_vib out of the reported score. These bugs are fixed: fit scores are 4 to 5 times lower, and the fitted T_rot of the example spectra goes up (for example 253 K → 332 K on `1.txt`).

v0.1 also computed the Boltzmann population of the emitting state C³Πu with the constants of the lower state B³Πg. It now uses the C-state constants. Since only B·J(J+1)/T_rot and ΔG_vib/T_vib enter the populations, this rescales every fitted T_rot by B_C/B_B = 1.115 and every fitted T_vib by about 1.17, with identical fit scores (`1.txt`: 332 K → 370 K). The R-branch method (which already used B_C) and T_vib by ratio are unchanged.

## Command-line tool

```bash
xspectra ./examples/data/temperature_analysis              # or: python -m xspectra.bin ...
xspectra spectrum.txt -o results --method lsq               # joint fit with uncertainty on T_rot
```

```
+-------------+------------------------+------------------------------+-------------------+-----------------------------+------------+
|   T_vib (K) | T_rot (K) - R branch   |   T_rot (K) - fit simulation |   Broadening (nm) |   Wavelength Deviation (nm) | Filename   |
+=============+========================+==============================+===================+=============================+============+
|     5167.45 | 302 ± 14               |                          370 |             0.083 |                       0.101 | 1.txt      |
|     5872.08 | 312 ± 8                |                          423 |             0.082 |                       0.096 | 2.txt      |
|     6326.15 | 363 ± 16               |                          544 |             0.077 |                       0.09  | 3.txt      |
+-------------+------------------------+------------------------------+-------------------+-----------------------------+------------+
```

All options: `xspectra --help` or the [documentation](docs.md#bin).

## Structure

- `src/xspectra/`: the library
  - `simulation`: molecular constants, energy levels, populations, Hönl-London and Franck-Condon factors, spectrum synthesis
  - `utils`: data processing, temperatures, fits
  - `atom`: NIST queries and line identification
  - `visualization`: plots
  - `bin`: command-line tool
- `rust/`: optional Rust core (`xspectra-core`, PyO3 + maturin)
- `tests/`: pytest suite, run with both backends (comparison with the v0.1 reference implementation, Rust vs numpy, fits on synthetic spectra, CLI)
- `examples/`: notebooks, data (`data/`), figures (`res/`), PDF exports (`pdf/`)
- `pictures/`: images used in this README
- `docs.md`: function reference

## License

GNU Lesser General Public License v3 (LGPL-3.0), see [`LICENSE`](LICENSE).

## Acknowledgments

Developed during the MODAL project (École polytechnique, 2025) for the spectral study of nitrogen plasma.

---

<a id="x-spectra-fr"></a>
# X-Spectra (FR)

X-Spectra est une bibliothèque Python d'analyse spectrale de plasma d'azote. Elle simule le second système positif de N₂ (C³Πu → B³Πg, tête de bande à 337 nm), ajuste la simulation sur des spectres mesurés pour obtenir les températures rotationnelle et vibrationnelle, et identifie des lampes atomiques à partir de la base NIST.

## Fonctionnalités

- **Traitement des données** : chargement d'images `.SPE`, filtrage, découpe, retrait du fond, normalisation.
- **Températures** : T_vib par rapport des pics (0,0)/(1,1), T_rot par régression de Boltzmann sur la branche R ou par ajustement du spectre simulé (avec incertitudes).
- **Simulation** : synthèse vectorisée du second système positif (branches P, Q, R, bandes vibrationnelles au choix, plusieurs profils de raie).
- **Raies atomiques** : requête NIST et score des atomes candidats.
- **Visualisation** et **outil en ligne de commande**.

## Installation

```bash
git clone https://github.com/hubert-ld/xspectra.git
cd xspectra
pip install -e ".[atom]"
```

## Ajustement et performances

- `get_best_fit` : descente par coordonnées (recherche de Brent bornée par paramètre) ;
- `fit_spectrum` : descente par coordonnées puis moindres carrés joints, avec incertitudes à 1σ.

La version 0.2 calcule la liste des raies une seule fois et garde en cache la matrice des profils : un ajustement complet à 5 paramètres passe de 9,8 s à 0,1 s, avec des spectres identiques à la version 0.1 à 1e-11 près. Le cœur Rust optionnel (`pip install ./rust`) descend à 15 ms ; il est utilisé automatiquement s'il est installé (`XSPECTRA_BACKEND=numpy` pour forcer numpy).

Les bugs de `get_best_fit` de la v0.1 (élargissement jamais ajusté, T_rot ajustée avec un élargissement forcé à 0,1 nm, T_vib absente du score) sont corrigés, et la population de l'état émetteur C utilise désormais les constantes de l'état C (et non B) : les T_rot obtenues par ajustement sur les spectres d'exemple augmentent (253 K → 370 K sur `1.txt`), la méthode de la branche R est inchangée.

## Utilisation

Voir les notebooks de [`examples/`](examples), la [documentation](docs.md) et `xspectra --help`.

## Licence

LGPL-3.0, voir [`LICENSE`](LICENSE).
