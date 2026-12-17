//! Synthèse de spectres : somme de profils de raie, avec fenêtre de
//! troncature quand le profil décroît assez vite.

use crate::physics::Lines;
use std::f64::consts::PI;

/// Profils disponibles (mêmes formules que xspectra.simulation).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Shape {
    Gaussian,
    Lorentzian,
    /// produit gaussienne x lorentzienne (gamma = 0.1), comme `voigt` en Python
    Voigt,
    Creneau,
    Trapezoidal,
}

impl Shape {
    pub fn parse(name: &str) -> Result<Self, String> {
        Ok(match name {
            "gaussian" => Shape::Gaussian,
            "lorentzian" => Shape::Lorentzian,
            "voigt" => Shape::Voigt,
            "creneau" => Shape::Creneau,
            "trapezoidal" | "trapzezoidal" => Shape::Trapezoidal,
            _ => return Err(format!("profil inconnu : {name}")),
        })
    }

    /// Demi-largeur au-delà de laquelle le profil est négligeable (ou nul).
    fn half_window(self, width: f64) -> Option<f64> {
        match self {
            // exp(-32) ~ 1e-14 relatif au pic de la raie
            Shape::Gaussian | Shape::Voigt => Some(8.0 * width),
            Shape::Creneau => Some(0.5 * width),
            Shape::Trapezoidal => Some(0.5 * TRAPEZE_WIDTH_BOTTOM),
            Shape::Lorentzian => None,
        }
    }

    #[inline]
    fn eval(self, dx: f64, width: f64) -> f64 {
        match self {
            Shape::Gaussian => gaussian(dx, width),
            Shape::Lorentzian => lorentzian(dx, width),
            Shape::Voigt => gaussian(dx, width) * lorentzian(dx, 0.1),
            Shape::Creneau => if dx.abs() < width / 2.0 { 2.0 } else { 0.0 },
            Shape::Trapezoidal => {
                let pente = 2.0 * 2.0 / (TRAPEZE_WIDTH_BOTTOM - width);
                (pente * TRAPEZE_WIDTH_BOTTOM / 2.0 - pente * dx.abs()).clamp(0.0, 2.0)
            }
        }
    }
}

const TRAPEZE_WIDTH_BOTTOM: f64 = 0.39;

#[inline]
fn gaussian(dx: f64, s: f64) -> f64 {
    (-(dx * dx) / (2.0 * s * s)).exp() / ((2.0 * PI).sqrt() * s)
}

#[inline]
fn lorentzian(dx: f64, g: f64) -> f64 {
    (g / PI) / (dx * dx + g * g)
}

fn is_increasing(w: &[f64]) -> bool {
    w.windows(2).all(|p| p[0] < p[1])
}

/// Espace de travail réutilisable (évite les allocations dans les fits).
///
/// Garde aussi en cache les profils de raie évalués sur la grille (stockage
/// en bandes : pour chaque raie, indice de début et valeurs) : tant que la
/// grille, la largeur et le profil ne changent pas, un nouveau spectre ne
/// coûte qu'une somme pondérée.
#[derive(Default)]
pub struct Workspace {
    pub p: Vec<f64>,
    key: Option<(u64, f64, Shape, bool, usize)>,
    starts: Vec<(usize, usize, usize)>, // (raie, début sur la grille, début dans `values`)
    values: Vec<f64>,
}

fn grid_hash(w: &[f64]) -> u64 {
    // FNV-1a sur les bits des flottants
    let mut h: u64 = 0xcbf29ce484222325;
    for x in w {
        h ^= x.to_bits();
        h = h.wrapping_mul(0x100000001b3);
    }
    h
}

/// Spectre non normalisé : w_i * Σ_k p_k f(w_i - λ_k).
/// `in_range_only` : ne garder que les raies de centre dans [w_0, w_{n-1}].
pub fn synthesize(
    w: &[f64],
    lines: &Lines,
    t_rot: f64,
    t_vib: f64,
    width: f64,
    shape: Shape,
    in_range_only: bool,
    ws: &mut Workspace,
    out: &mut [f64],
) -> Result<(), String> {
    if shape == Shape::Trapezoidal && width >= TRAPEZE_WIDTH_BOTTOM {
        return Err("width_top must be smaller than width_bottom".into());
    }
    out.iter_mut().for_each(|x| *x = 0.0);
    let n = w.len();
    if n == 0 || lines.is_empty() {
        return Ok(());
    }
    lines.intensities(t_rot, t_vib, &mut ws.p);
    let (wmin, wmax) = (w[0], w[n - 1]);
    let window = if is_increasing(w) { shape.half_window(width) } else { None };

    let key = (grid_hash(w), width, shape, in_range_only, lines.len());
    if ws.key != Some(key) {
        ws.starts.clear();
        ws.values.clear();
        for k in 0..lines.len() {
            let mu = lines.wavelength[k];
            if in_range_only && (mu < wmin || mu > wmax) {
                continue;
            }
            let (lo, hi) = match window {
                Some(h) => (w.partition_point(|&x| x < mu - h), w.partition_point(|&x| x <= mu + h)),
                None => (0, n),
            };
            ws.starts.push((k, lo, ws.values.len()));
            for i in lo..hi {
                ws.values.push(shape.eval(w[i] - mu, width) * w[i]);
            }
        }
        ws.key = Some(key);
    }

    let m = ws.starts.len();
    for idx in 0..m {
        let (k, lo, off) = ws.starts[idx];
        let end = if idx + 1 < m { ws.starts[idx + 1].2 } else { ws.values.len() };
        let p = ws.p[k];
        if p == 0.0 {
            continue;
        }
        let vals = &ws.values[off..end];
        for (o, v) in out[lo..lo + vals.len()].iter_mut().zip(vals) {
            *o += p * v;
        }
    }
    Ok(())
}

pub fn normalize(out: &mut [f64]) {
    let m = out.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    if m != 0.0 && m.is_finite() {
        out.iter_mut().for_each(|x| *x /= m);
    }
}
