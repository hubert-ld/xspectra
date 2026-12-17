//! Physique du second système positif de N2 (C3Πu -> B3Πg).
//!
//! Port fidèle de `xspectra.simulation.get_line_list` / `line_intensities`.

pub const T_C3P: f64 = 89136.9;
pub const T_B3P: f64 = 59619.3;
pub const OMEGA_E_C3P: f64 = 2047.17;
pub const OMEGA_E_B3P: f64 = 1733.39;
pub const OMEGA_CHI_C3P: f64 = 28.445;
pub const OMEGA_CHI_B3P: f64 = 14.122;
pub const B_C3P: f64 = 1.825;
pub const B_B3P: f64 = 1.637;
pub const A_C3P: f64 = 42.2;
pub const A_B3P: f64 = 39.2;

/// hc/k en K.cm (CODATA 2018, valeurs exactes de scipy.constants)
pub const HC_K: f64 = 6.626_070_15e-34 * 299_792_458.0 * 1e2 / 1.380_649e-23;

pub const FRANCK_CONDON: [[f64; 13]; 5] = [
    [4.55e-1, 3.31e-1, 1.45e-1, 4.94e-2, 1.45e-2, 3.87e-3, 9.68e-4, 2.31e-4, 5.36e-5, 1.21e-5, 2.61e-6, 5.23e-7, 9.1e-8],
    [3.88e-1, 2.29e-2, 2.12e-1, 2.02e-1, 1.09e-1, 4.43e-2, 1.52e-2, 4.68e-3, 1.33e-3, 3.57e-4, 9.15e-5, 2.25e-5, 5.22e-6],
    [1.34e-1, 3.35e-1, 2.3e-2, 6.91e-2, 1.69e-1, 1.41e-1, 7.72e-2, 3.32e-2, 1.23e-2, 4.12e-3, 1.27e-3, 3.69e-4, 1.03e-4],
    [2.16e-2, 2.52e-1, 2.04e-1, 8.81e-2, 6.56e-3, 1.02e-4, 1.37e-1, 9.93e-2, 5.26e-2, 2.31e-2, 8.95e-3, 3.16e-3, 1.03e-3],
    [1.15e-3, 5.66e-2, 3.26e-1, 1.13e-1, 1.16e-1, 2.45e-3, 4.7e-2, 1.09e-1, 1.04e-1, 6.67e-2, 3.4e-2, 1.5e-2, 5.97e-3],
];

#[inline]
fn term(t: f64, we: f64, wx: f64, b: f64, a: f64, v: f64, j: f64, sign: f64) -> f64 {
    // spin-orbite * |Omega| * L nul car L = 0 dans le code historique
    let vib = we * (v + 0.5) - wx * (v + 0.5) * (v + 0.5);
    let q = a / (2.0 * (j + 1.0));
    t + vib + b * j * (j + 1.0) + sign * q * (j + 0.5)
}

/// Liste de raies, structure de tableaux.
#[derive(Clone, Debug, Default)]
pub struct Lines {
    pub v1: Vec<u32>,
    pub v2: Vec<u32>,
    pub j1: Vec<u32>,
    pub j2: Vec<u32>,
    pub wavelength: Vec<f64>,
    pub amplitude: Vec<f64>,
    pub e_vib_pop: Vec<f64>,
    pub e_rot_pop: Vec<f64>,
}

impl Lines {
    pub fn len(&self) -> usize {
        self.wavelength.len()
    }
    pub fn is_empty(&self) -> bool {
        self.wavelength.is_empty()
    }

    /// Même ordre que la version numpy : pour chaque (v', v''), signe, Sigma,
    /// les branches (J', J'-1), (J', J'+1), (J', J').
    pub fn new(v_pairs: &[(u32, u32)], nb_rot_levels: u32, signs: &[f64], n_sigma: usize) -> Result<Self, String> {
        let mut out = Lines::default();
        let n = nb_rot_levels as i64;
        let mut branches: Vec<(u32, u32)> = Vec::new();
        for i in 1..n { branches.push((i as u32, (i - 1) as u32)); }
        for i in 0..n - 1 { branches.push((i as u32, (i + 1) as u32)); }
        for i in 1..n { branches.push((i as u32, i as u32)); }

        for &(v1, v2) in v_pairs {
            if v1 as usize >= FRANCK_CONDON.len() || v2 as usize >= FRANCK_CONDON[0].len() {
                return Err(format!("pas de facteur de Franck-Condon pour (v'={v1}, v''={v2})"));
            }
            let fc = FRANCK_CONDON[v1 as usize][v2 as usize];
            for &sign in signs {
                for _ in 0..n_sigma {
                    for &(j1, j2) in &branches {
                        let (fj1, fj2) = (j1 as f64, j2 as f64);
                        let e1 = term(T_C3P, OMEGA_E_C3P, OMEGA_CHI_C3P, B_C3P, A_C3P, v1 as f64, fj1, sign);
                        let e2 = term(T_B3P, OMEGA_E_B3P, OMEGA_CHI_B3P, B_B3P, A_B3P, v2 as f64, fj2, sign);
                        let l = 1e7 / (e1 - e2);
                        let hl = if j2 == j1 {
                            (2.0 * fj1 + 1.0) / (fj1 * (fj1 + 1.0)).max(1.0)
                        } else if j2 + 1 == j1 {
                            (fj1 + 1.0) * (fj1 - 1.0) / fj1.max(1.0)
                        } else {
                            (fj1 + 2.0) * fj1 / (fj1 + 1.0)
                        };
                        let fv1 = v1 as f64 + 0.5;
                        out.v1.push(v1);
                        out.v2.push(v2);
                        out.j1.push(j1);
                        out.j2.push(j2);
                        out.wavelength.push(l);
                        out.amplitude.push(fc * hl / l.powi(5));
                        out.e_vib_pop.push(OMEGA_E_C3P * fv1 - OMEGA_CHI_C3P * fv1 * fv1);
                        out.e_rot_pop.push(B_C3P * fj1 * (fj1 + 1.0)); // population de l'état haut C
                    }
                }
            }
        }
        Ok(out)
    }

    /// Intensités relatives (calcul en log, maximum de l'exposant ramené à 0).
    pub fn intensities(&self, t_rot: f64, t_vib: f64, out: &mut Vec<f64>) {
        out.clear();
        let mut emax = f64::NEG_INFINITY;
        for k in 0..self.len() {
            let e = -HC_K * (self.e_vib_pop[k] / t_vib + self.e_rot_pop[k] / t_rot);
            if e > emax { emax = e; }
            out.push(e);
        }
        for k in 0..self.len() {
            out[k] = self.amplitude[k] * (out[k] - emax).exp();
        }
    }
}
