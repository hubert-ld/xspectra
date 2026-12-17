"""
Simulation du second système positif de N2 (C3Pi_u -> B3Pi_g).

Les fonctions scalaires (niveaux d'énergie, populations, Hönl-London,
coefficients d'Einstein) sont conservées telles quelles pour l'usage
pédagogique et les notebooks. La synthèse de spectres (`get_spectrum`,
`get_spectrum_deg_free`, `get_whole_spectrum`) est vectorisée : la liste
des raies (positions et facteurs indépendants de la température) est
calculée une seule fois et mise en cache, puis chaque spectre se réduit à
un produit matrice-vecteur.
"""
from collections import OrderedDict
from functools import lru_cache

import numpy as np
import scipy as sp
from scipy import constants as const

from xspectra import _backend


# Constantes cf Ochkin
T_C3P = 89136.9 # cm-1
T_B3P = 59619.3 # cm-1

omega_e_C3P = 2047.17 # cm^-1
omega_e_B3P = 1733.39 # cm^-1

omega_chi_C3P = 28.445 # cm^-1
omega_chi_B3P = 14.122 # cm^-1

# Influence du rotationnel
B_C3P = 1.825
B_B3P = 1.637

couplage_spin_orbite_C3P = 6 # cm-1
couplage_spin_orbite_B3P = 18 # cm-1

A_C3P = 42.2 # cm-1
A_B3P = 39.2 # cm-1


# Facteurs de Franck-Condon q(v', v'') : lignes v' (état C), colonnes v'' (état B)
franck_condon_factors = np.array([
    [4.55e-1, 3.31e-1, 1.45e-1, 4.94e-2, 1.45e-2, 3.87e-3, 9.68e-4, 2.31e-4, 5.36e-5, 1.21e-5, 2.61e-6, 5.23e-7, 9.1e-8],
    [3.88e-1, 2.29e-2, 2.12e-1, 2.02e-1, 1.09e-1, 4.43e-2, 1.52e-2, 4.68e-3, 1.33e-3, 3.57e-4, 9.15e-5, 2.25e-5, 5.22e-6],
    [1.34e-1, 3.35e-1, 2.3e-2, 6.91e-2, 1.69e-1, 1.41e-1, 7.72e-2, 3.32e-2, 1.23e-2, 4.12e-3, 1.27e-3, 3.69e-4, 1.03e-4],
    [2.16e-2, 2.52e-1, 2.04e-1, 8.81e-2, 6.56e-3, 1.02e-4, 1.37e-1, 9.93e-2, 5.26e-2, 2.31e-2, 8.95e-3, 3.16e-3, 1.03e-3],
    [1.15e-3, 5.66e-2, 3.26e-1, 1.13e-1, 1.16e-1, 2.45e-3, 4.7e-2, 1.09e-1, 1.04e-1, 6.67e-2, 3.4e-2, 1.5e-2, 5.97e-3],
])

# hc/k en K.cm : E[cm-1] / T[K] * HC_K = E / (k T)
HC_K = const.h * const.c * 1e2 / const.k


def cm2J(x):
    return x*sp.constants.h*sp.constants.c*10**2


# ---------------------------------------------------------------------------
# Fonctions scalaires (API historique)
# ---------------------------------------------------------------------------

def get_energy_function_given_state(omega_e=omega_e_B3P, omega_chi=omega_chi_B3P, A=A_B3P, couplage_spin_orbite=couplage_spin_orbite_B3P, T=T_B3P, B=B_B3P):
    def energy_function(v=0, j=0, L=0, Sigma=0, sign_state=0, in_cm=True):
        """
        Calculate the energy components and total energy of a molecular state.
        Works with scalars or numpy arrays.
        Parameters:
            v (int, optional): Vibrational quantum number. Default is 0.
            j (int, optional): Rotational quantum number. Default is 0.
            L (int, optional): Orbital angular momentum quantum number. Default is 0.
            Sigma (int, optional): Spin quantum number. Default is 0.
            sign_state (int, optional): Sign of the state +1 for e and -1 for f. Default is 0 to avoid the effect
            in_cm (bool, optional): If True, return energy in cm⁻¹. If False, return energy in joules. Default is True.
        Returns:
            tuple: (T, T_vib, T_rot, T + T_vib + T_rot)
        """
        T_vib = omega_e*(v+0.5) - omega_chi*(v+0.5)**2

        # T_rot - Plus compliqué pour la dégénérescence
        Omega = L + Sigma
        q = A / (2*(j+1))
        T_rot = B*(j*(j+1)) + couplage_spin_orbite * np.abs(Omega) * L + sign_state * q * (j+0.5)
        if in_cm:
            return (T, T_vib, T_rot, T + T_vib + T_rot)
        return (cm2J(T), cm2J(T_vib), cm2J(T_rot), cm2J(T + T_vib + T_rot))
    return energy_function

energy_function_B3P = get_energy_function_given_state(omega_e=omega_e_B3P, omega_chi=omega_chi_B3P, A=A_B3P, couplage_spin_orbite=couplage_spin_orbite_B3P, T=T_B3P, B=B_B3P)
energy_function_C3P = get_energy_function_given_state(omega_e=omega_e_C3P, omega_chi=omega_chi_C3P, A=A_C3P, couplage_spin_orbite=couplage_spin_orbite_C3P, T=T_C3P, B=B_C3P)

def get_botzmann_population_distribution(T_e=T_B3P, omega_e=omega_e_B3P, omega_chi=omega_chi_B3P, B=B_B3P):
    """
    Return a function to compute the population distribution of the vibrational levels of the specified electronic state
    Parameters
    ----------
    T_e : float
        Energy of the electronic state in cm^-1
    omega_e : float
        Vibrational constant in cm^-1
    omega_chi : float
        Anharmonicity constant in cm^-1
    B : float
        Rotational constant in cm^-1

    Returns
    -------
    function
        A function that computes the Boltzmann population distribution for a given vibrational (v) and rotational (J) level
    """
    def boltzmann_population_distribution_given_state(sigma=2, S=1, L=1, v=0, J=0, T_el=1_000, T_rot=1_000, T_vib=1_000):
        """
        Computes the probabilty of population of an energy level given the temperature of the electronic, rotational and vibrational states
        sigma : int
            2 for homonuclear molecules, 1 for heteronuclear molecules
        S : float
            Spin multiplicity
        L : int
            Lambda quantum number
        v, J : int
            vibrational and rotational levels
        T_el, T_rot, T_vib : float
            electronic, rotational and vibrational temperatures in K
        """
        #! TODO Ajouter L(J, P, P') dans la formule
        E_e, E_vib, E_rot, _ = energy_f(v=v, j=J, in_cm=False) # on veut en joules
        # g_e = (2-delta(0,Lambda))(2S+1)-> dégénérescence du niveau électronique
        g_e = 2 * (2*S+1) if L !=0 else 2*S+1

        return g_e*(2*J+1)*np.exp(-E_e/(const.k*T_el)) * np.exp(-E_vib/(const.k*T_vib)) * np.exp(-E_rot/(const.k*T_rot)) / sigma

    energy_f = get_energy_function_given_state(omega_e=omega_e, omega_chi=omega_chi, T=T_e, B=B)
    return boltzmann_population_distribution_given_state

population_distribution_B3P = get_botzmann_population_distribution(T_e=T_B3P, omega_e=omega_e_B3P, omega_chi=omega_chi_B3P, B=B_B3P)
population_distribution_C3P = get_botzmann_population_distribution(T_e=T_C3P, omega_e=omega_e_C3P, omega_chi=omega_chi_C3P, B=B_C3P)

def get_hl_factor(L1, L2, J1, J2):
    """
    Get the Hönl-London factor for the transition between two states

    Parameters
    ----------
    L1, L2 : int
        Lambda quantum numbers of the upper and lower states
    J1, J2 : int
        Rotational levels of the upper and lower states

    Returns
    -------
    float
        Hönl-London factor

    Raises
    ------
    ValueError
        If the input quantum numbers are invalid.
    """
    if not all(isinstance(x, (int, np.integer)) for x in [L1, L2, J1, J2]):
        raise ValueError("All quantum numbers must be integers.")

    if L2 == L1:
        if J2 == J1:  # Q branch
            if J1 == 0:
                raise ValueError("J1 cannot be 0 for this transition.")
            return (L1**2 * (2*J1+1)) / (J1 * (J1+1))
        elif J2 == J1 - 1:  # R branch
            return (J1+L1)*(J1-L1)/J1
        elif J2 == J1 + 1:  # P branch
            return (J1+L1+1)*(J1-L1+1)/(J1+1)
        raise ValueError("Invalid quantum numbers for transition with L2 == L1.")

    elif L2 == L1 + 1:
        if J2 == J1:  # Q branch
            return ((J1-L1)*(J1+L1+1)*(2*J1+1)) / (4*J1*(J1+1))
        elif J2 == J1 - 1:  # R branch
            return (J1+L1)*(J1+L1+1)/(4*(J1+1))
        elif J2 == J1 + 1:  # P branch
            return (J1+L1+1)*(J1+L1+2)/(4*(J1+1))
        raise ValueError("Invalid quantum numbers for transition with L2 == L1 + 1.")

    elif L2 == L1 - 1:
        if J2 == J1 - 1:  # R branch
            return (J1-L1)*(J1-L1+1)/(4*(J1+1))
        elif J2 == J1 + 1:  # P branch
            return (J1-L1+1)*(J1-L1+2)/(4*(J1+1))
        raise ValueError("Invalid quantum numbers for transition with L2 == L1 - 1.")

    raise ValueError(f"Invalid quantum numbers for transition: {(L1, L2, J1, J2)}.")

def get_A(l, L1, L2, v1, v2, J1, J2):
    """
    Get the Einstein A coefficient for the transition between two states
    Parameters
    ----------
    l : float
        Wavelength of the transition in nm
    L1, L2 : int
        Lambda quantum numbers of the upper and lower states
    v1, v2 : int
        Vibrational levels of the upper and lower states
    J1, J2 : int
        Rotational levels of the upper and lower states
    """
    # NB : l est en nm, f n'est donc pas en Hz (facteur constant, sans effet après normalisation)
    f = const.c / l
    # TODO ajouter le facteur 2S+1
    delta_factor = 2 if L1 == 0 else 1
    g_el = delta_factor * (2*1+1) # poids statistique du niveau
    R = 1 # moment de transition electronique #* il faudrait trouver une formule pour ça
    fc_factor = franck_condon_factors[v1,v2] #* facteur de Franck Condon
    hl_factor = get_hl_factor(L1, L2, J1, J2) #* facteur de hönl-london

    return (64 * (np.pi ** 4 ) * (f ** 3) ) / (3*const.h*const.c**3*g_el*(2*J1+1)) * R**2 * fc_factor * hl_factor


def get_transition_probability(l, n_1=1, L1=1, L2=1, v1=0, v2=0, J1=0, J2=0):
    """
    Get's the probability of transition between two levels for a given wavelength l
    Parameters
    ----------
    l : float
        Wavelength of the transition in nm
    n_1 : float
        Quantity of matter in the upper level
    """
    A = get_A(l, L1, L2, v1, v2, J1, J2)
    return n_1 * (A/(4*np.pi)) * const.h * const.c / l


# ---------------------------------------------------------------------------
# Profils de raie (acceptent des tableaux et le broadcasting numpy)
# ---------------------------------------------------------------------------

def gaussian(X, mu, sigma=0.1):
    return np.exp(-((X - mu) ** 2) / (2 * sigma ** 2)) / (np.sqrt(2 * np.pi) * sigma)

def trapzezoidal(X, mu, width_top=0.22, width_bottom=0.39, intensity=2):
    """Profil trapézoïdal centré sur mu."""
    assert width_top < width_bottom, "width_top must be smaller than width_bottom"
    pente = 2*(intensity) / (width_bottom - width_top)
    return np.clip(pente*width_bottom/2- pente * np.abs(X - mu), 0, intensity)

def creneau(X, mu, width=0.22, intensity=2):
    """Profil créneau centré sur mu."""
    return intensity * (np.abs(X - mu) < width/2)

def lorentzian(X, mu, gamma=0.1):
    return (gamma / np.pi) / ((X - mu) ** 2 + gamma ** 2)

def voigt(X, mu, sigma=0.1, gamma=0.1):
    """
    Voigt profile
    """
    # TODO : implementer la fonction de voigt (actuellement produit gaussienne x lorentzienne)
    return gaussian(X, mu, sigma) * lorentzian(X, mu, gamma)


# Profils connus du cœur Rust (les autres passent par numpy)
_RUST_SHAPES = {gaussian: "gaussian", lorentzian: "lorentzian", voigt: "voigt",
                creneau: "creneau", trapzezoidal: "trapezoidal"}


@lru_cache(maxsize=64)
def _rust_line_list(v_pairs, nb_rot_levels, sign_states, n_sigma):
    return _backend.core.LineList(list(v_pairs), nb_rot_levels, [float(s) for s in sign_states], n_sigma)


def _rust_shape(shape):
    """Nom du profil pour le cœur Rust, ou None si numpy doit être utilisé."""
    if not _backend.use_rust():
        return None
    try:
        return _RUST_SHAPES.get(shape)
    except TypeError:  # objet non hachable
        return None


# ---------------------------------------------------------------------------
# Liste de raies vectorisée
# ---------------------------------------------------------------------------

@lru_cache(maxsize=64)
def get_line_list(v_pairs=((0, 0),), nb_rot_levels=60, sign_states=(0,), Sigmas=(0,)):
    """
    Liste de toutes les raies (v', J') -> (v'', J'') du système C -> B.

    Les branches sont générées comme dans la boucle historique : pour
    J' = i dans [0, nb_rot_levels) on prend (i, i-1) si i >= 1,
    (i, i+1) si i+1 < nb_rot_levels et (i, i) si i > 0.

    Returns
    -------
    dict de tableaux numpy (lecture seule) :
        v1, v2, j1, j2, sign, wavelength (nm),
        amplitude : FC * HL / lambda^5 (partie indépendante de T de l'intensité),
        E_vib_pop, E_rot_pop : énergies (cm-1) utilisées dans la population
        de Boltzmann de l'état haut (constantes de l'état B, cf. code historique).
    """
    i = np.arange(nb_rot_levels)
    j1 = np.concatenate([i[1:], i[:-1], i[1:]])
    j2 = np.concatenate([i[1:] - 1, i[:-1] + 1, i[1:]])

    vv = np.asarray(v_pairs, dtype=int).reshape(-1, 2)
    grid = np.array([(a, b, s, sg) for (a, b) in vv for s in sign_states for sg in Sigmas], dtype=float).reshape(-1, 4)
    n_rot = len(j1)
    v1 = np.repeat(grid[:, 0].astype(int), n_rot)
    v2 = np.repeat(grid[:, 1].astype(int), n_rot)
    sign = np.repeat(grid[:, 2], n_rot)
    Sigma = np.repeat(grid[:, 3], n_rot)
    j1 = np.tile(j1, len(grid))
    j2 = np.tile(j2, len(grid))

    E1 = energy_function_C3P(v=v1, j=j1, Sigma=Sigma, sign_state=sign)[3]
    E2 = energy_function_B3P(v=v2, j=j2, Sigma=Sigma, sign_state=sign)[3]
    wavelength = 1e7 / (E1 - E2)

    # Hönl-London pour Lambda' = Lambda'' = 1
    hl = np.where(j2 == j1, (2 * j1 + 1) / np.maximum(j1 * (j1 + 1), 1),
         np.where(j2 == j1 - 1, (j1 + 1.0) * (j1 - 1.0) / np.maximum(j1, 1),
                  (j1 + 2.0) * j1 / (j1 + 1.0)))
    amplitude = franck_condon_factors[v1, v2] * hl / wavelength ** 5

    # Population de l'état haut : constantes B3P (comportement historique)
    E_vib_pop = omega_e_B3P * (v1 + 0.5) - omega_chi_B3P * (v1 + 0.5) ** 2
    E_rot_pop = B_B3P * j1 * (j1 + 1)

    out = dict(v1=v1, v2=v2, j1=j1, j2=j2, sign=sign, wavelength=wavelength,
               amplitude=amplitude, E_vib_pop=E_vib_pop, E_rot_pop=E_rot_pop)
    for a in out.values():
        a.setflags(write=False)
    return out


def line_intensities(lines, T_rot=300, T_vib=300, T_el=300):
    """
    Intensités relatives des raies (max = 1) pour des températures données.

    I ∝ FC · HL / λ⁵ · exp(-E_vib/kT_vib - E_rot/kT_rot) : les autres
    facteurs du modèle (dégénérescence 2J+1, terme électronique, constantes)
    se simplifient. Le calcul est fait en log pour éviter les underflows.
    T_el n'a aucun effet sur les intensités relatives (conservé pour l'API).
    """
    expo = -HC_K * (lines["E_vib_pop"] / T_vib + lines["E_rot_pop"] / T_rot)
    expo = expo - expo.max()
    return lines["amplitude"] * np.exp(expo)


# Cache des matrices de profils : la grille et l'élargissement ne changent pas
# quand on ajuste les températures.
_PROFILE_CACHE = OrderedDict()
_PROFILE_CACHE_SIZE = 16


def _profile_matrix(wavelengths, centers, sigma_exp, shape, key):
    ck = (key, shape, float(sigma_exp), wavelengths.shape, hash(wavelengths.tobytes()))
    G = _PROFILE_CACHE.get(ck)
    if G is not None:
        _PROFILE_CACHE.move_to_end(ck)
        return G
    G = shape(wavelengths[None, :], centers[:, None], sigma_exp) * wavelengths[None, :]
    _PROFILE_CACHE[ck] = G
    if len(_PROFILE_CACHE) > _PROFILE_CACHE_SIZE:
        _PROFILE_CACHE.popitem(last=False)
    return G


def synthesize(wavelengths, lines, T_rot=300, T_vib=300, T_el=300, sigma_exp=0.1, shape=gaussian,
               in_range_only=False, cache_key=None):
    """
    Spectre (non normalisé, à une constante près) : somme des profils de raie
    pondérés par les intensités, multipliée par la longueur d'onde.

    in_range_only : ne garder que les raies dont le centre est dans
    [wavelengths[0], wavelengths[-1]] (comportement de get_whole_spectrum).
    """
    wavelengths = np.asarray(wavelengths, dtype=float)
    centers = lines["wavelength"]
    p = line_intensities(lines, T_rot=T_rot, T_vib=T_vib, T_el=T_el)
    if in_range_only:
        m = (centers >= wavelengths[0]) & (centers <= wavelengths[-1])
        centers, p = centers[m], p[m]
    if len(centers) == 0:
        return np.zeros(len(wavelengths))
    if cache_key is None:
        G = shape(wavelengths[None, :], centers[:, None], sigma_exp) * wavelengths[None, :]
    else:
        G = _profile_matrix(wavelengths, centers, sigma_exp, shape, (cache_key, in_range_only))
    return p @ G


def _normalize(spectrum):
    M = np.max(spectrum) if len(spectrum) else 0
    if M == 0:
        return spectrum
    return spectrum / M


# ---------------------------------------------------------------------------
# Synthèse de spectres (API historique)
# ---------------------------------------------------------------------------

def get_spectrum(wavelengths, v1=0, v2=0, nb_rot_levels=60,T_el=300, T_rot=300, T_vib=300, sigma_exp=0.1, shape=gaussian):
    """
    Spectre normalisé de la bande (v1 -> v2) sur la grille `wavelengths` (nm).
    """
    key = (((v1, v2),), nb_rot_levels, (0,), (0,))
    name = _rust_shape(shape)
    if name is not None:
        return _rust_line_list(key[0], nb_rot_levels, (0,), 1).spectrum(
            np.ascontiguousarray(wavelengths, dtype=float), T_rot, T_vib, sigma_exp, name)
    lines = get_line_list(*key)
    return _normalize(synthesize(wavelengths, lines, T_rot=T_rot, T_vib=T_vib, T_el=T_el,
                                 sigma_exp=sigma_exp, shape=shape, cache_key=key))


def get_spectrum_deg_free(wavelengths, S=1, v1=0, v2=0, nb_rot_levels=60,T_el=300, T_rot=300, T_vib=300, sigma_exp=0.1, shape=gaussian):
    """
    Comme get_spectrum, en levant la dégénérescence Lambda (états e/f) et en
    sommant sur Sigma = -S..S.
    """
    key = (((v1, v2),), nb_rot_levels, (-1, 1), tuple(int(s) for s in np.arange(-S, S + 1, 1)))
    name = _rust_shape(shape)
    if name is not None:
        return _rust_line_list(key[0], nb_rot_levels, (-1, 1), len(key[3])).spectrum(
            np.ascontiguousarray(wavelengths, dtype=float), T_rot, T_vib, sigma_exp, name)
    lines = get_line_list(*key)
    return _normalize(synthesize(wavelengths, lines, T_rot=T_rot, T_vib=T_vib, T_el=T_el,
                                 sigma_exp=sigma_exp, shape=shape, cache_key=key))


def dichotomy_search(func, x0, x1, tol=1e-5):
    """
    Perform a dichotomy search to find the root of a function within a specified interval.

    Raises
    ------
    ValueError
        If the function does not change sign over the interval.
    """
    f0 = func(x0)
    if f0 * func(x1) > 0:
        raise ValueError("Function does not change sign over the interval.")

    while abs(x1 - x0) > tol:
        mid = (x0 + x1) / 2
        fm = func(mid)
        if fm == 0:
            return mid
        elif fm * f0 < 0:
            x1 = mid
        else:
            x0, f0 = mid, fm

    return (x0 + x1) / 2


def get_whole_spectrum(wavelengths, nb_vib_levels=5, nb_rot_levels=60,  T_el=300, T_rot=300, T_vib=300, sigma_exp=0.1, shape=gaussian, relative_addition=None):
    """
    Compute the whole spectrum for a given range of wavelengths based on vibrational and rotational transitions.
    Parameters:
        wavelengths (numpy.ndarray): Increasing array of wavelengths (in nm) over which the spectrum is computed.
        nb_vib_levels (int, optional): Number of vibrational levels to consider (v', v'' < nb_vib_levels). Default is 5.
        nb_rot_levels (int, optional): Number of rotational levels to consider. Default is 60.
        T_el, T_rot, T_vib (float, optional): Temperatures in Kelvin. Default is 300.
        sigma_exp (float, optional): Width parameter of the line shape function. Default is 0.1.
        shape (callable, optional): Line shape function f(wavelengths, center, sigma). Default is `gaussian`.
        relative_addition (float, optional): if set, each line is only added on
            ± relative_addition * sigma_exp / 2 around its center (faster for
            very large grids, approximate).
    Returns:
        numpy.ndarray: Normalized spectrum array corresponding to the input wavelengths.
    Notes:
        Only lines whose center lies within [wavelengths[0], wavelengths[-1]] are added.
    """
    wavelengths = np.asarray(wavelengths, dtype=float)
    v_pairs = tuple((a, b) for a in range(nb_vib_levels) for b in range(nb_vib_levels))
    key = (v_pairs, nb_rot_levels, (0,), (0,))
    lines = get_line_list(*key)

    name = _rust_shape(shape)
    if relative_addition is None and name is not None:
        spectrum = _rust_line_list(v_pairs, nb_rot_levels, (0,), 1).spectrum(
            wavelengths, T_rot, T_vib, sigma_exp, name, in_range_only=True, normalized=False)
    elif relative_addition is None:
        spectrum = synthesize(wavelengths, lines, T_rot=T_rot, T_vib=T_vib, T_el=T_el,
                              sigma_exp=sigma_exp, shape=shape, in_range_only=True, cache_key=key)
    else:
        wmin, wmax = wavelengths[0], wavelengths[-1]
        centers = lines["wavelength"]
        p = line_intensities(lines, T_rot=T_rot, T_vib=T_vib, T_el=T_el)
        m = (centers >= wmin) & (centers <= wmax)
        centers, p = centers[m], p[m]
        resolution = (wmax - wmin) / len(wavelengths)
        plage_sum = int(relative_addition * sigma_exp / 2 / resolution)
        mid = np.clip(np.searchsorted(wavelengths, centers) - 1, 0, len(wavelengths) - 1)
        offsets = np.arange(-plage_sum, plage_sum)
        idx = mid[:, None] + offsets[None, :]
        valid = (idx >= 0) & (idx < len(wavelengths))
        idx_c = np.clip(idx, 0, len(wavelengths) - 1)
        wl = wavelengths[idx_c]
        contrib = shape(wl, centers[:, None], sigma_exp) * p[:, None] * wl
        spectrum = np.bincount(idx_c[valid], weights=contrib[valid], minlength=len(wavelengths))

    M = np.max(spectrum)
    if M == 0:
        print("Attention, le spectre est nul")
        print("Voici les paramètres utilisés :")
        print(f"\tnb_vib_levels : {nb_vib_levels}")
        print(f"\tnb_rot_levels : {nb_rot_levels}")
        print(f"\tT_el : {T_el}")
        print(f"\tT_rot : {T_rot}")
        print(f"\tT_vib : {T_vib}")
        print(f"\tsigma_exp : {sigma_exp}")
        print(f"\tshape : {shape}")
        print(f"\trelative_addition : {relative_addition}")
        return spectrum
    return spectrum/M
