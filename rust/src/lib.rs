//! Cœur Rust de xspectra, exposé en Python sous `xspectra_core`.

pub mod fit;
pub mod physics;
pub mod synth;

use numpy::{PyArray1, PyArray2, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2, PyUntypedArrayMethods};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

use crate::fit::{coordinate_descent, Problem, Score};
use crate::physics::Lines;
use crate::synth::{normalize, synthesize, Shape, Workspace};

fn err(e: String) -> PyErr {
    PyValueError::new_err(e)
}

/// Liste de raies du système C -> B (même construction que
/// `xspectra.simulation.get_line_list`).
#[pyclass(frozen, module = "xspectra_core")]
struct LineList {
    lines: Lines,
    /// espace de travail (cache des profils) partagé entre appels
    ws: std::sync::Mutex<Workspace>,
}

#[pymethods]
impl LineList {
    #[new]
    #[pyo3(signature = (v_pairs, nb_rot_levels=60, signs=vec![0.0], n_sigma=1))]
    fn new(v_pairs: Vec<(u32, u32)>, nb_rot_levels: u32, signs: Vec<f64>, n_sigma: usize) -> PyResult<Self> {
        let lines = Lines::new(&v_pairs, nb_rot_levels, &signs, n_sigma).map_err(err)?;
        Ok(LineList { lines, ws: std::sync::Mutex::new(Workspace::default()) })
    }

    fn __len__(&self) -> usize {
        self.lines.len()
    }

    #[getter]
    fn wavelength<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        PyArray1::from_slice(py, &self.lines.wavelength)
    }

    #[getter]
    fn amplitude<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        PyArray1::from_slice(py, &self.lines.amplitude)
    }

    /// Intensités relatives des raies.
    fn intensities<'py>(&self, py: Python<'py>, t_rot: f64, t_vib: f64) -> Bound<'py, PyArray1<f64>> {
        let mut p = Vec::new();
        self.lines.intensities(t_rot, t_vib, &mut p);
        PyArray1::from_vec(py, p)
    }

    /// Spectre sur la grille `wavelengths` (normalisé par défaut).
    #[pyo3(signature = (wavelengths, t_rot, t_vib, sigma_exp, shape="gaussian", in_range_only=false, normalized=true))]
    fn spectrum<'py>(
        &self,
        py: Python<'py>,
        wavelengths: PyReadonlyArray1<'py, f64>,
        t_rot: f64,
        t_vib: f64,
        sigma_exp: f64,
        shape: &str,
        in_range_only: bool,
        normalized: bool,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let shape = Shape::parse(shape).map_err(err)?;
        let w: Vec<f64> = wavelengths.as_array().iter().copied().collect();
        let lines = &self.lines;
        let ws = &self.ws;
        let out = py.detach(move || -> Result<Vec<f64>, String> {
            let mut out = vec![0.0; w.len()];
            let mut guard = ws.lock().unwrap_or_else(|e| e.into_inner());
            synthesize(&w, lines, t_rot, t_vib, sigma_exp, shape, in_range_only, &mut guard, &mut out)?;
            if normalized {
                normalize(&mut out);
            }
            Ok(out)
        }).map_err(err)?;
        Ok(PyArray1::from_vec(py, out))
    }

    /// Plusieurs spectres d'un coup : `params` est un tableau (n, 5) de
    /// lignes [T_vib, T_rot, sigma, décalage, étirement]. Renvoie (n, len(wavelengths)).
    #[pyo3(signature = (wavelengths, params, shape="gaussian", in_range_only=false))]
    fn spectra<'py>(
        &self,
        py: Python<'py>,
        wavelengths: PyReadonlyArray1<'py, f64>,
        params: PyReadonlyArray2<'py, f64>,
        shape: &str,
        in_range_only: bool,
    ) -> PyResult<Bound<'py, PyArray2<f64>>> {
        let shape = Shape::parse(shape).map_err(err)?;
        if params.shape()[1] != 5 {
            return Err(err("params doit être de forme (n, 5)".into()));
        }
        let w: Vec<f64> = wavelengths.as_array().iter().copied().collect();
        let prm = params.as_array().to_owned();
        let lines = &self.lines;
        let n = w.len();
        let rows = prm.nrows();
        let flat = py.detach(move || -> Result<Vec<f64>, String> {
            let mut flat = vec![0.0; rows * n];
            let mut ws = Workspace::default();
            let mut grid = vec![0.0; n];
            for r in 0..rows {
                let p = prm.row(r);
                for (g, x) in grid.iter_mut().zip(&w) {
                    *g = p[4] * x + p[3];
                }
                let out = &mut flat[r * n..(r + 1) * n];
                synthesize(&grid, lines, p[1], p[0], p[2], shape, in_range_only, &mut ws, out)?;
                normalize(out);
            }
            Ok(flat)
        }).map_err(err)?;
        let arr = PyArray1::from_vec(py, flat);
        Ok(arr.reshape([rows, n])?)
    }

    /// Descente par coordonnées (même algorithme que utils.get_best_fit).
    /// `init` et `ranges` sont dans l'ordre T_vib, T_rot, sigma, décalage,
    /// étirement ; une plage `None` fige le paramètre.
    /// Renvoie (score, params, historique [(score, params)], nfev).
    #[pyo3(signature = (wavelengths, target, init, ranges, nb_steps=10, shape="gaussian", in_range_only=false, score="sum_squares"))]
    fn fit<'py>(
        &self,
        py: Python<'py>,
        wavelengths: PyReadonlyArray1<'py, f64>,
        target: PyReadonlyArray1<'py, f64>,
        init: [f64; 5],
        ranges: [Option<(f64, f64)>; 5],
        nb_steps: usize,
        shape: &str,
        in_range_only: bool,
        score: &str,
    ) -> PyResult<(f64, [f64; 5], Vec<(f64, [f64; 5])>, usize)> {
        let shape = Shape::parse(shape).map_err(err)?;
        let score = Score::parse(score).map_err(err)?;
        let w: Vec<f64> = wavelengths.as_array().iter().copied().collect();
        let t: Vec<f64> = target.as_array().iter().copied().collect();
        if w.len() != t.len() {
            return Err(err("wavelengths et target n'ont pas la même taille".into()));
        }
        let lines = &self.lines;
        let out = py.detach(move || {
            let pb = Problem { wavelengths: &w, target: &t, lines, shape, in_range_only, score };
            coordinate_descent(&pb, init, ranges, nb_steps)
        });
        Ok((out.score, out.params, out.history, out.nfev))
    }
}

#[pymodule]
fn xspectra_core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<LineList>()?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    Ok(())
}
