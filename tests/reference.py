"""
Implémentation de référence : boucle raie par raie du code d'origine
(v0.1), écrite avec les fonctions scalaires de xspectra.simulation. Sert à
vérifier les versions vectorisées. Seule différence avec la v0.1 : la
population de l'état haut utilise les constantes de l'état C
(population_distribution_C3P) au lieu de celles de l'état B.
"""
import numpy as np

from xspectra import simulation as sim


def _l_prob(v1, j1, v2, j2, T_el, T_rot, T_vib, Sigma=0, sign_state=0):
    E_1 = sim.energy_function_C3P(v=v1, j=j1, Sigma=Sigma, sign_state=sign_state)[3]
    E_2 = sim.energy_function_B3P(v=v2, j=j2, Sigma=Sigma, sign_state=sign_state)[3]
    l = 1 / (E_1 - E_2) * 1e7
    n_1 = sim.population_distribution_C3P(v=v1, J=j1, T_el=T_el, T_rot=T_rot, T_vib=T_vib) / (l * 1e9)
    return l, sim.get_transition_probability(l, n_1=n_1, L1=1, L2=1, v1=v1, v2=v2, J1=int(j1), J2=int(j2))


def _branches(nb_rot_levels):
    for i in range(nb_rot_levels):
        if i - 1 >= 0:
            yield i, i - 1
        if i + 1 < nb_rot_levels:
            yield i, i + 1
        if i > 0:
            yield i, i


def ref_spectrum(w, v1=0, v2=0, nb_rot_levels=60, T_el=300, T_rot=300, T_vib=300, sigma_exp=0.1, shape=sim.gaussian):
    s = np.zeros(len(w))
    for j1, j2 in _branches(nb_rot_levels):
        l, p = _l_prob(v1, j1, v2, j2, T_el, T_rot, T_vib)
        s += shape(w, l, sigma_exp) * p * w
    return s / s.max()


def ref_spectrum_deg_free(w, S=1, v1=0, v2=0, nb_rot_levels=60, T_el=300, T_rot=300, T_vib=300, sigma_exp=0.1, shape=sim.gaussian):
    s = np.zeros(len(w))
    for Sigma in np.arange(-S, S + 1, 1):
        for sign_state in (-1, 1):
            for j1, j2 in _branches(nb_rot_levels):
                l, p = _l_prob(v1, j1, v2, j2, T_el, T_rot, T_vib, Sigma=Sigma, sign_state=sign_state)
                s += shape(w, l, sigma_exp) * p * w
    return s / s.max()


def ref_whole_spectrum(w, nb_vib_levels=5, nb_rot_levels=60, T_el=300, T_rot=300, T_vib=300, sigma_exp=0.1, shape=sim.gaussian):
    s = np.zeros(len(w))
    for v1 in range(nb_vib_levels):
        for v2 in range(nb_vib_levels):
            for j1, j2 in _branches(nb_rot_levels):
                l, p = _l_prob(v1, j1, v2, j2, T_el, T_rot, T_vib)
                if w[0] <= l <= w[-1]:
                    s += shape(w, l, sigma_exp) * p * w
    return s / s.max()
