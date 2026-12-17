//! Ajustement par descente par coordonnées, identique à
//! `xspectra.utils.get_best_fit` (recherche 1D de Brent bornée, port de
//! `scipy.optimize._minimize_scalar_bounded`).

use crate::physics::Lines;
use crate::synth::{normalize, synthesize, Shape, Workspace};

/// Port de scipy `_minimize_scalar_bounded` (fminbound).
pub fn fminbound<F: FnMut(f64) -> f64>(mut f: F, x1: f64, x2: f64, xatol: f64, maxiter: usize) -> f64 {
    if x2 <= x1 {
        return x1;
    }
    let sqrt_eps = 2.2e-16_f64.sqrt();
    let golden_mean = 0.5 * (3.0 - 5.0_f64.sqrt());
    let (mut a, mut b) = (x1, x2);
    let mut fulc = a + golden_mean * (b - a);
    let (mut nfc, mut xf) = (fulc, fulc);
    let (mut rat, mut e) = (0.0_f64, 0.0_f64);
    let mut x;
    let mut fx = f(xf);
    let mut num = 1;
    let (mut ffulc, mut fnfc) = (fx, fx);
    let mut xm = 0.5 * (a + b);
    let mut tol1 = sqrt_eps * xf.abs() + xatol / 3.0;
    let mut tol2 = 2.0 * tol1;

    while (xf - xm).abs() > (tol2 - 0.5 * (b - a)) {
        let mut golden = true;
        if e.abs() > tol1 {
            golden = false;
            let mut r = (xf - nfc) * (fx - ffulc);
            let mut q = (xf - fulc) * (fx - fnfc);
            let mut p = (xf - fulc) * q - (xf - nfc) * r;
            q = 2.0 * (q - r);
            if q > 0.0 {
                p = -p;
            }
            q = q.abs();
            r = e;
            e = rat;
            if p.abs() < (0.5 * q * r).abs() && p > q * (a - xf) && p < q * (b - xf) {
                rat = p / q;
                x = xf + rat;
                if (x - a) < tol2 || (b - x) < tol2 {
                    let si = sign0(xm - xf);
                    rat = tol1 * si;
                }
            } else {
                golden = true;
            }
        }
        if golden {
            e = if xf >= xm { a - xf } else { b - xf };
            rat = golden_mean * e;
        }
        let si = sign0(rat);
        x = xf + si * rat.abs().max(tol1);
        let fu = f(x);
        num += 1;
        if fu <= fx {
            if x >= xf { a = xf; } else { b = xf; }
            fulc = nfc; ffulc = fnfc;
            nfc = xf; fnfc = fx;
            xf = x; fx = fu;
        } else {
            if x < xf { a = x; } else { b = x; }
            if fu <= fnfc || nfc == xf {
                fulc = nfc; ffulc = fnfc;
                nfc = x; fnfc = fu;
            } else if fu <= ffulc || fulc == xf || fulc == nfc {
                fulc = x; ffulc = fu;
            }
        }
        xm = 0.5 * (a + b);
        tol1 = sqrt_eps * xf.abs() + xatol / 3.0;
        tol2 = 2.0 * tol1;
        if num >= maxiter {
            break;
        }
    }
    xf
}

/// sign(x) + (x == 0), comme dans scipy
#[inline]
fn sign0(x: f64) -> f64 {
    if x > 0.0 { 1.0 } else if x < 0.0 { -1.0 } else { 1.0 }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Score {
    SumSquares,
    SumAbs,
    SumSquaresLog,
}

impl Score {
    pub fn parse(name: &str) -> Result<Self, String> {
        Ok(match name {
            "sum_squares" => Score::SumSquares,
            "sum_abs" => Score::SumAbs,
            "sum_squares_log" => Score::SumSquaresLog,
            _ => return Err(format!("méthode de score inconnue : {name}")),
        })
    }
    fn eval(self, target: &[f64], model: &[f64]) -> f64 {
        let it = target.iter().zip(model);
        match self {
            Score::SumSquares => it.map(|(a, b)| (a - b) * (a - b)).sum(),
            Score::SumAbs => it.map(|(a, b)| (a - b).abs()).sum(),
            Score::SumSquaresLog => it.map(|(a, b)| (a / b).ln().powi(2)).sum(),
        }
    }
}

/// Indices des paramètres : T_vib, T_rot, sigma, décalage, étirement
pub const NAMES: [&str; 5] = ["T_vib", "T_rot", "sigma_exp", "w_decalage", "w_scale"];
const TOLS: [f64; 5] = [1e-1, 1e-1, 1e-5, 1e-5, 1e-8];

pub struct Problem<'a> {
    pub wavelengths: &'a [f64],
    pub target: &'a [f64],
    pub lines: &'a Lines,
    pub shape: Shape,
    pub in_range_only: bool,
    pub score: Score,
}

pub struct Evaluator<'a> {
    pb: &'a Problem<'a>,
    grid: Vec<f64>,
    model: Vec<f64>,
    ws: Workspace,
    pub nfev: usize,
}

impl<'a> Evaluator<'a> {
    pub fn new(pb: &'a Problem<'a>) -> Self {
        let n = pb.wavelengths.len();
        Evaluator { pb, grid: vec![0.0; n], model: vec![0.0; n], ws: Workspace::default(), nfev: 0 }
    }

    /// Score pour params = [T_vib, T_rot, sigma, décalage, étirement]
    pub fn score(&mut self, p: &[f64; 5]) -> f64 {
        self.nfev += 1;
        for (g, w) in self.grid.iter_mut().zip(self.pb.wavelengths) {
            *g = p[4] * w + p[3];
        }
        if synthesize(&self.grid, self.pb.lines, p[1], p[0], p[2], self.pb.shape,
                      self.pb.in_range_only, &mut self.ws, &mut self.model).is_err() {
            return f64::INFINITY;
        }
        normalize(&mut self.model);
        self.pb.score.eval(self.pb.target, &self.model)
    }
}

pub struct FitOutput {
    pub params: [f64; 5],
    pub score: f64,
    /// (score, params) après chaque passe
    pub history: Vec<(f64, [f64; 5])>,
    pub nfev: usize,
}

/// Descente par coordonnées : `ranges[i] = Some((lo, hi))` pour les
/// paramètres libres, dans l'ordre T_vib, T_rot, sigma, décalage, étirement.
pub fn coordinate_descent(pb: &Problem, init: [f64; 5], ranges: [Option<(f64, f64)>; 5], nb_steps: usize) -> FitOutput {
    let mut ev = Evaluator::new(pb);
    let mut params = init;
    let mut score = ev.score(&params);
    let mut history = Vec::with_capacity(nb_steps);
    for _ in 0..nb_steps {
        for i in 0..5 {
            if let Some((lo, hi)) = ranges[i] {
                let base = params;
                params[i] = fminbound(|x| { let mut q = base; q[i] = x; ev.score(&q) }, lo, hi, TOLS[i], 500);
            }
        }
        score = ev.score(&params);
        history.push((score, params));
    }
    FitOutput { params, score, history, nfev: ev.nfev }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fminbound_parabola() {
        let x = fminbound(|x| (x - 1.234) * (x - 1.234) + 3.0, -10.0, 10.0, 1e-8, 500);
        assert!((x - 1.234).abs() < 1e-6);
    }

    #[test]
    fn fit_recovers_synthetic_parameters() {
        let lines = Lines::new(&[(0, 0)], 60, &[0.0], 1).unwrap();
        let w: Vec<f64> = (0..300).map(|i| 335.3 + 2.7 * i as f64 / 299.0).collect();
        let grid: Vec<f64> = w.iter().map(|x| x + 0.12).collect();
        let mut target = vec![0.0; w.len()];
        let mut ws = Workspace::default();
        synthesize(&grid, &lines, 420.0, 2000.0, 0.075, Shape::Gaussian, false, &mut ws, &mut target).unwrap();
        normalize(&mut target);
        let pb = Problem { wavelengths: &w, target: &target, lines: &lines, shape: Shape::Gaussian, in_range_only: false, score: Score::SumSquares };
        let out = coordinate_descent(&pb, [2000.0, 1000.0, 0.1, 0.0, 1.0],
                                     [None, Some((100.0, 1200.0)), Some((0.05, 0.12)), Some((-0.5, 0.5)), None], 6);
        assert!((out.params[1] - 420.0).abs() < 2.0, "{:?}", out.params);
        assert!((out.params[2] - 0.075).abs() < 1e-3);
        assert!((out.params[3] - 0.12).abs() < 1e-3);
    }
}
