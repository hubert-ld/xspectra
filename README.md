<div align="center">

# X-Spectra

**Spectral analysis of nitrogen plasma, from raw spectrometer data to rotational and vibrational temperatures.**

![Python](https://img.shields.io/badge/python-%E2%89%A5%203.10-3776AB?logo=python&logoColor=white)
![License](https://img.shields.io/badge/license-LGPL--3.0-blue)
![Tests](https://img.shields.io/badge/tests-pytest-0A9EDC?logo=pytest&logoColor=white)
![Rust](https://img.shields.io/badge/core-Rust%20(optional)-B7410E?logo=rust&logoColor=white)

<img src="./examples/res/spectrum_simulation.png" alt="Measured N2 spectrum and fitted simulation" width="80%">

*Measured spectrum of a nitrogen discharge (blue) and the fitted simulation of the N₂ second positive system (orange).*

[Features](#features) · [Installation](#installation) · [Quick start](#quick-start) · [How it works](#how-it-works) · [Command line](#command-line) · [Examples](#examples) · [Version française](#x-spectra-en-français)

</div>

---

## Features

| | |
| --- | --- |
| **Simulation** | Synthetic spectra of the N₂ second positive system (C³Πu → B³Πg, band head at 337.1 nm): P, Q and R branches, any vibrational band with tabulated Franck-Condon factors, Gaussian, Lorentzian, Voigt-like, rectangular or trapezoidal slit functions. |
| **Temperatures** | T_vib from the (0,0)/(1,1) band ratio, T_rot from a Boltzmann plot of the R branch, or both from a fit of the simulated spectrum, with uncertainties. |
| **Data processing** | Read `.SPE` camera images and text spectra, filter, cut, remove background, normalize, find peaks. |
| **Atomic lamps** | Query the NIST Atomic Spectra Database and rank candidate atoms against detected lines. |
| **Speed** | Vectorized numpy engine, plus an optional Rust core that runs synthesis and fits natively (a full 5-parameter fit in about 15 ms). |
| **Command line** | `xspectra <file or folder>` processes a batch of spectra and writes a results table and plots. |

## Installation

```bash
git clone https://github.com/hubert-ld/xspectra.git
cd xspectra
pip install -e ".[atom]"      # [atom] adds astropy/astroquery for NIST queries
```

Requires Python ≥ 3.10. To run the tests: `pip install -e ".[dev]"` then `pytest`.

### Optional Rust core

The [`rust/`](rust) folder contains `xspectra-core`, a Rust extension (PyO3) that computes the line list, synthesizes spectra and runs the whole coordinate-descent fit natively. It needs a Rust toolchain ([rustup](https://rustup.rs)):

```bash
pip install ./rust      # builds and installs xspectra-core
```

xspectra uses it automatically when it is installed and falls back to numpy otherwise. Built-in line shapes and models (`get_spectrum`, `get_whole_spectrum`) go through Rust; custom shapes or models use numpy. Both engines give the same spectra to 1e-11.

```python
import xspectra
xspectra.get_backend()           # "rust" or "numpy"
xspectra.set_backend("numpy")    # or XSPECTRA_BACKEND=numpy
```

## Quick start

```python
import numpy as np
import xspectra.simulation as sim
import xspectra.utils as utils

# Load a spectrum (wavelength in nm, intensity) and remove the background
data = utils.delete_background(np.loadtxt("examples/data/temperature_analysis/1.txt"))
w, s = data[:, 0], data[:, 1]

# Analytical methods
i00, i11 = utils.find_index_primary_peaks(w, s)
T_vib = utils.compute_t_vib_by_ratio(s, i1=i00, i2=i11)
T_rot, dT_rot = utils.compute_Trot_with_branch(w, s, J_range=(8, 20))

# Fit of the whole simulated spectrum, with uncertainties
res = utils.fit_spectrum(
    w, s, T_vib=1500,
    T_rot_range=(100, 1200), T_vib_range=(500, 8000),
    elargissement_range=(0.05, 0.12), w_decalage_range=(-2, 2),
    modelisation_spectrum_function=sim.get_whole_spectrum,
)
print(f"T_rot = {res['T_rot']:.0f} ± {res['uncertainties']['T_rot']:.0f} K")

# Or simply simulate a spectrum
spectrum = sim.get_spectrum(np.linspace(334, 338, 2000), T_rot=400, T_vib=3000, sigma_exp=0.05)
```

## How it works

### Spectrum model

Each rovibronic line (v′, J′) → (v″, J″) sits at

$$\lambda = \frac{10^7}{E_C(v', J') - E_B(v'', J'')}\ \text{nm}, \qquad E(v, J) = T_e + \omega_e\left(v + \tfrac12\right) - \omega_e x_e\left(v + \tfrac12\right)^2 + B\,J(J+1)$$

with the molecular constants of Ochkin. Its intensity combines the Franck-Condon factor $q_{v'v''}$, the Hönl-London factor $S_{J'J''}$ and the Boltzmann population of the emitting state C³Πu:

$$I \propto \frac{q_{v'v''}\, S_{J'J''}}{\lambda^5}\ \exp\left(-\frac{G_C(v')}{k T_{vib}} - \frac{B_C\, J'(J'+1)}{k T_{rot}}\right)$$

Lines are convolved with the slit function and the spectrum is normalized to its maximum.

<div align="center">
<img src="./examples/res/spectrum_rot_dual.png" alt="P, Q and R branches of the (0,0) band" width="85%">

*Lines of the (0,0) band before convolution: P, Q and R branches.*
</div>

### Fitting

The simulation is fitted on five parameters: T_rot, T_vib, the line broadening, and a linear correction of the wavelength calibration (shift and stretch). The distance between simulation and measurement is unimodal in each parameter:

<div align="center">
<img src="./examples/res/scores_function.png" alt="Fit distance as a function of each parameter" width="95%">
</div>

Two routines are available:

- **`get_best_fit`**: coordinate descent, one bounded 1-D Brent search per parameter and per pass. Fast and robust.
- **`fit_spectrum`**: a few coordinate-descent passes, then a joint least-squares refinement (`scipy.optimize.least_squares`). It accounts for correlations between parameters and returns 1σ uncertainties and the correlation matrix.

The line list is computed once and cached, and so are the line profiles: when only the temperatures change, a new spectrum costs a single matrix-vector product.

| 1024-point spectrum, Apple Silicon | v0.1 | numpy | Rust core |
| --- | ---: | ---: | ---: |
| `get_whole_spectrum`, new broadening | 9.6 ms | 0.72 ms | 0.07 ms |
| `get_whole_spectrum`, only temperatures change | 9.6 ms | 0.03 ms | 0.02 ms |
| R-band fit (3 parameters) | 0.45 s | 16 ms | 3 ms |
| 5-parameter fit, whole spectrum | 9.8 s | 94 ms | 15 ms |
| `fit_spectrum` (joint least squares) | – | 116 ms | 20 ms |

### Results on the example spectra

From [`Temperature_analysis.ipynb`](examples/Temperature_analysis.ipynb), fit on the whole spectrum:

| Spectrum | T_vib, band ratio | T_vib, fit | T_rot, R branch | T_rot, fit |
| :---: | ---: | ---: | ---: | ---: |
| `1.txt` | 5167 K | 4307 K | 302 ± 14 K | 356 K |
| `2.txt` | 5872 K | 4518 K | 312 ± 8 K | 395 K |
| `3.txt` | 6326 K | 6119 K | 363 ± 16 K | 502 K |

<details>
<summary><b>Changes in v0.2 that affect fitted temperatures</b></summary>

- v0.1 never fitted the broadening when `elargissement_range` was given (it tested `w_scale_range` instead), fitted T_rot and T_vib with the broadening forced to 0.1 nm, and left T_vib out of the reported score. Fit scores are now 4 to 5 times lower.
- v0.1 computed the population of the emitting state C³Πu with the constants of the lower state B³Πg. Only $B\,J(J+1)/T_{rot}$ and $G(v)/T_{vib}$ enter the population, so this rescaled every fitted T_rot by $B_C/B_B = 1.115$ and every fitted T_vib by about 1.17.

The R-branch method and the band-ratio T_vib are unchanged. Notebook outputs were regenerated with v0.2; the PDF exports in `examples/pdf/` predate it.
</details>

## Command line

```bash
xspectra examples/data/temperature_analysis                 # a whole folder
xspectra spectrum.txt -o results --method lsq -sp           # joint fit, save and show plots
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

The command line fits the (0,0) band only, between 335.3 and 338 nm (`-fl` to change it), which is why its T_rot differs from the whole-spectrum fit above. All options: `xspectra --help` or the [documentation](docs.md#bin).

## Examples

| Notebook | Content |
| --- | --- |
| [`simulation.ipynb`](examples/simulation.ipynb) | Energy levels, populations, P/Q/R branches, Fortrat diagram, slit functions, whole spectrum. |
| [`Temperature_analysis.ipynb`](examples/Temperature_analysis.ipynb) | T_vib and T_rot of three discharge spectra by band ratio, Boltzmann plot and simulation fit. |
| [`atom_lights.ipynb`](examples/atom_lights.ipynb) | Identification of the gas in spectral lamps from NIST lines. |

<div align="center">
<img src="./examples/res/atoms_scores.png" alt="Atom identification scores" width="70%">

*Lamp identification: argon and neon have the most matching lines and the lowest distance score.*
</div>

## Project structure

```
xspectra/
├── src/xspectra/
│   ├── simulation.py      # molecular constants, line list, spectrum synthesis
│   ├── utils.py           # data processing, temperatures, fits
│   ├── atom.py            # NIST queries and line identification
│   ├── visualization.py   # plots
│   ├── bin.py             # command-line tool
│   └── _backend.py        # numpy / Rust engine selection
├── rust/                  # optional Rust core (xspectra-core, PyO3 + maturin)
├── tests/                 # pytest suite, run with both engines
├── examples/              # notebooks, data, figures (res/), PDF exports
├── pictures/              # figures used in docs.md
└── docs.md                # function reference
```

## Documentation and contributing

The full function reference is in [`docs.md`](docs.md). Contributions are welcome: see [`CONTRIBUTING.md`](CONTRIBUTING.md).

## License

GNU Lesser General Public License v3 (LGPL-3.0), see [`LICENSE`](LICENSE).

Developed during the MODAL project at École polytechnique (2025) for the spectral study of nitrogen plasma.

---

<a id="x-spectra-en-français"></a>
## X-Spectra en français

X-Spectra est une bibliothèque Python d'analyse spectrale de plasma d'azote. Elle simule le second système positif de N₂ (C³Πu → B³Πg, tête de bande à 337,1 nm) et l'ajuste sur des spectres mesurés pour obtenir les températures rotationnelle et vibrationnelle. Elle calcule aussi ces températures par des méthodes analytiques (rapport des bandes (0,0)/(1,1), droite de Boltzmann sur la branche R) et identifie le gaz de lampes spectrales à partir de la base NIST.

```bash
pip install -e ".[atom]"
xspectra examples/data/temperature_analysis
```

- **Ajustement** : `get_best_fit` fait une descente par coordonnées (recherche de Brent bornée par paramètre). `fit_spectrum` la complète par des moindres carrés joints qui donnent les incertitudes.
- **Performances** : la v0.2 calcule la liste des raies une seule fois et garde les profils en cache. Un ajustement complet passe de 9,8 s à 0,1 s, avec des spectres identiques à la v0.1. Le cœur Rust optionnel (`pip install ./rust`) descend à 15 ms ; il est utilisé automatiquement s'il est installé (`XSPECTRA_BACKEND=numpy` pour forcer numpy).
- **Résultats** : deux corrections de la v0.2 modifient les températures ajustées. D'abord, l'élargissement est réellement ajusté. Ensuite, la population de l'état émetteur C utilise désormais ses propres constantes et non celles de l'état B. Les méthodes analytiques sont inchangées.

Les exemples sont dans [`examples/`](examples) et la documentation des fonctions dans [`docs.md`](docs.md).
