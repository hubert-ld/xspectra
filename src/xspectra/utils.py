import numpy as np
import imageio.v2 as imageio
from xspectra.simulation import *
from scipy import constants as const
import os


# Traitons les valeurs pour ne garder que les valeurs 5%-95%
def filter_data(data, v=5):
    q05, q95 = np.percentile(data, [v, 100-v])
    return np.clip(data, q05, q95)

def load_data(file):
    data = imageio.imread(file)
    return data

def compute_spectra(data, normalize=True):
    spectrum = np.sum(data, axis=0)
        
    if normalize:
        spectrum = spectrum / np.max(spectrum)
        
    return spectrum

def extract_spectrum(file, cut_proportion=0.75, filter_data_value=5, normalize=True):
    data = imageio.imread(file)
    
    if filter_data_value is not None:
        data = filter_data(data, filter_data_value)
        
        
    if cut_proportion is not None: 
        data = cut_data(data, proportion=cut_proportion)
    
    return compute_spectra(data, normalize)

def borne_spectra(spectra, borne=5):
    m, M = np.min(spectra), np.percentile(spectra, [100-borne])
    return np.clip(spectra, m, M)

def get_maxima_image(filename):
    data = load_data(filename)
    return np.max(data)

def get_quantile_image(filename, q=0.95):
    """
    Get the q-quantile
    """
    data = load_data(filename)
    return np.quantile(data, q)

def cut_data(*args, **kwargs):
    """
    Cut the data on a middle bandwidth
    Define :
    
    propotion: proportion of the data to keep
    
    or a tuple of two values to define the cuts
    
    custs : tuple of two values to define the cuts
    
    """
    data = args[0]
    if "cuts" in kwargs:
        return data[kwargs["cuts"][0]:kwargs["cuts"][1]]
    else:
        proportion = kwargs.get('proportion', 0.75)
        cuts = int(data.shape[0] * (1-proportion)/2), int(data.shape[0] * (1+proportion)/2)
        return data[cuts[0]:cuts[1],:]
    
    
def get_winspec_spectra(filename="../data/2025-03-28-capillary-discharge/spectra-337.txt"):
    import pandas as pd
    data = pd.DataFrame()
    with open(filename, "r") as file:
        for _ in range(3):
            line = file.readline().strip().split("\t")
            data[line[0]] = line[1:]
        
    return data


def get_points_folder(folder, method="maxima", kyrill=False):
    files = os.listdir(folder)
    delays = []
    values = []
    for file in sorted(files):
        if file.endswith(".SPE"):
            if kyrill :
                delay = file[-9:-6]
            else:
                delay = file.split("-")[-1].split(".")[0][1:]
            # print(delay)
            delays.append(int(delay))
            values.append(load_data(os.path.join(folder, file)))
            
    return np.array(delays), np.array(values)


def get_temp_vib(r):
    return 3.954e-20 / (const.k * np.log(r * ((franck_condon_factors[1][1] * 337.09546)/(franck_condon_factors[0][0] * 333.81134))))

def transform(X, x1=337.459, y1=337.095, x2=334.44, y2=333.81):
    """
    Transforme les coordonnées (x1, y1) en (x2, y2)
    """
    return (y2-y1) / (x2-x1) * (X - x1) + y1

#### Calcul de T_vib ######

def compute_t_vib_by_ratio(spectrum, i1=529, i2=169):
    spectrum = spectrum.copy()
    # spectrum -= min(spectrum)
    r = spectrum[i1] / spectrum[i2]
    return get_temp_vib(r)


#### METHODE FIT SPECTRE THEORIQUE #######

def compute_score_fit(spectrum, fit, method="sum_squares"):
    """
    Compute the score of the fit
    """
    if method == "sum_squares":
        return np.sum((spectrum - fit)**2) 
    elif method == "sum_abs":
        return np.sum(np.abs(spectrum - fit))
    elif method == "sum_squares_log":
        return np.sum((np.log(spectrum/fit))**2)
        

def trichotomy(f, a, b, tol=1e-5):
    """
    Minimum d'une fonction unimodale sur [a, b] (recherche par section dorée).

    Remplace l'ancienne trichotomie (deux évaluations par itération, réduction
    de 1/3) : la section dorée réutilise un point à chaque itération et
    réduit l'intervalle de 38 %, soit ~2,4x moins d'évaluations pour la même
    tolérance.
    """
    invphi = (np.sqrt(5) - 1) / 2
    c = b - invphi * (b - a)
    d = a + invphi * (b - a)
    fc, fd = f(c), f(d)
    while (b - a) > tol:
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - invphi * (b - a)
            fc = f(c)
        else:
            a, c, fc = c, d, fd
            d = a + invphi * (b - a)
            fd = f(d)
    return (a + b) / 2


def minimize_1d(f, a, b, tol=1e-5):
    """
    Minimum d'une fonction unimodale sur [a, b] avec la méthode de Brent
    bornée (interpolation parabolique + section dorée). Typiquement 3 à 5x
    moins d'évaluations que la trichotomie pour la même tolérance absolue.
    """
    from scipy.optimize import minimize_scalar
    if b <= a:
        return a
    res = minimize_scalar(f, bounds=(a, b), method="bounded", options={"xatol": tol})
    return res.x


def _rust_fit(wavelengths, spectrum, params, ranges, nb_steps, model_function, score_method):
    """Délègue get_best_fit au cœur Rust pour les modèles intégrés, sinon None."""
    from xspectra import _backend
    from xspectra import simulation as _sim
    if not _backend.use_rust() or score_method not in ("sum_squares", "sum_abs", "sum_squares_log"):
        return None
    if model_function is _sim.get_spectrum:
        lines, in_range = _sim._rust_line_list(((0, 0),), 60, (0,), 1), False
    elif model_function is _sim.get_whole_spectrum:
        v_pairs = tuple((a, b) for a in range(5) for b in range(5))
        lines, in_range = _sim._rust_line_list(v_pairs, 60, (0,), 1), True
    else:
        return None
    init = [float(params[k]) for k in ("T_vib", "T_rot", "sigma_exp", "w_decalage", "w_scale")]
    rng = [None if r is None else (float(r[0]), float(r[1])) for r in ranges]
    score, values, history, _ = lines.fit(np.ascontiguousarray(wavelengths), np.ascontiguousarray(spectrum),
                                          init, rng, nb_steps=nb_steps, in_range_only=in_range, score=score_method)
    return score, values, history


def get_best_fit(wavelengths, spectrum, T_el=1_000, T_vib=907, T_rot=1_000, elargissement=0.1, w_decalage=0, w_scale=1, w_scale_range=None, T_vib_range=None,T_rot_range=None, elargissement_range=None, w_decalage_range=None, verbose=False, nb_steps=10, modelisation_spectrum_function=get_spectrum, score_method="sum_squares"):
    """
    Ajuste le spectre simulé sur `spectrum` par descente par coordonnées.

    À chaque passe (nb_steps passes), chaque paramètre dont la plage est
    donnée est optimisé seul (recherche 1D de Brent), les autres étant fixés.
    On suppose donc la distance unimodale en chaque paramètre sur sa plage.

    Paramètres ajustables (valeur initiale / plage) :
        T_vib / T_vib_range, T_rot / T_rot_range (K),
        elargissement / elargissement_range (nm, paramètre du profil),
        w_decalage / w_decalage_range (nm), w_scale / w_scale_range :
        la grille simulée est w_scale * wavelengths + w_decalage.

    Returns
    -------
    score, T_vib, T_rot, elargissement, w_decalage, w_scale
    """
    wavelengths = np.asarray(wavelengths, dtype=float)
    spectrum = np.asarray(spectrum, dtype=float)
    params = dict(T_vib=T_vib, T_rot=T_rot, sigma_exp=elargissement, w_decalage=w_decalage, w_scale=w_scale)

    rust = _rust_fit(wavelengths, spectrum, params, [T_vib_range, T_rot_range, elargissement_range,
                     w_decalage_range, w_scale_range], nb_steps, modelisation_spectrum_function, score_method)
    if rust is not None:
        score, values, history = rust
        if verbose:
            for i, (sc, v) in enumerate(history):
                print(f"Iteration {i+1:3d} | Score: {sc:8.3f} | Elargissement: {v[2]:6.3f} nm | T_vib = {v[0]:6.0f} | T_rot: {v[1]:6.0f} K | Scale {v[4]:1.8f} | Décalage: {v[3]:4.4f} nm")
        return score, values[0], values[1], values[2], values[3], values[4]

    def score_of(p):
        model = modelisation_spectrum_function(p["w_scale"] * wavelengths + p["w_decalage"], T_el=T_el,
                                               T_vib=p["T_vib"], T_rot=p["T_rot"], sigma_exp=p["sigma_exp"])
        return compute_score_fit(spectrum, model, method=score_method)

    # (nom, plage, tolérance) dans l'ordre historique
    free = [(name, rng, tol) for name, rng, tol in [
        ("T_vib", T_vib_range, 1e-1),
        ("T_rot", T_rot_range, 1e-1),
        ("sigma_exp", elargissement_range, 1e-5),
        ("w_decalage", w_decalage_range, 1e-5),
        ("w_scale", w_scale_range, 1e-8),
    ] if rng is not None]

    score = score_of(params)
    for i in range(nb_steps):
        for name, (lo, hi), tol in free:
            def f(x, name=name):
                q = dict(params); q[name] = x
                return score_of(q)
            params[name] = minimize_1d(f, lo, hi, tol=tol)
        score = score_of(params)
        if verbose:
            print(f"Iteration {i+1:3d} | Score: {score:8.3f} | Elargissement: {params['sigma_exp']:6.3f} nm | T_vib = {params['T_vib']:6.0f} | T_rot: {params['T_rot']:6.0f} K | Scale {params['w_scale']:1.8f} | Décalage: {params['w_decalage']:4.4f} nm")

    return score, params["T_vib"], params["T_rot"], params["sigma_exp"], params["w_decalage"], params["w_scale"]


def fit_spectrum(wavelengths, spectrum, T_el=1_000, T_vib=1_000, T_rot=300, elargissement=0.1, w_decalage=0, w_scale=1,
                 T_vib_range=None, T_rot_range=None, elargissement_range=None, w_decalage_range=None, w_scale_range=None,
                 modelisation_spectrum_function=get_spectrum, nb_steps=2, verbose=False):
    """
    Ajustement joint de tous les paramètres libres par moindres carrés
    (scipy.optimize.least_squares, région de confiance bornée), avec
    estimation des incertitudes à 1 sigma à partir du jacobien.

    On part d'une descente par coordonnées rapide (`get_best_fit`, nb_steps
    passes) pour se placer dans le bon bassin, puis on affine conjointement :
    cela tient compte des corrélations entre paramètres (par exemple T_rot
    et élargissement) que la descente par coordonnées ignore.

    Mêmes paramètres que get_best_fit. Retourne un dict :
        score, T_vib, T_rot, elargissement, w_decalage, w_scale,
        uncertainties (dict des écarts-types des paramètres libres),
        correlation (matrice de corrélation, ordre de `free_parameters`),
        free_parameters, success, nfev.
    """
    from scipy.optimize import least_squares

    wavelengths = np.asarray(wavelengths, dtype=float)
    spectrum = np.asarray(spectrum, dtype=float)
    ranges = dict(T_vib=T_vib_range, T_rot=T_rot_range, sigma_exp=elargissement_range,
                  w_decalage=w_decalage_range, w_scale=w_scale_range)

    if nb_steps > 0:
        _, T_vib, T_rot, elargissement, w_decalage, w_scale = get_best_fit(
            wavelengths, spectrum, T_el=T_el, T_vib=T_vib, T_rot=T_rot, elargissement=elargissement,
            w_decalage=w_decalage, w_scale=w_scale, T_vib_range=T_vib_range, T_rot_range=T_rot_range,
            elargissement_range=elargissement_range, w_decalage_range=w_decalage_range,
            w_scale_range=w_scale_range, modelisation_spectrum_function=modelisation_spectrum_function,
            nb_steps=nb_steps, verbose=verbose)
    params = dict(T_vib=T_vib, T_rot=T_rot, sigma_exp=elargissement, w_decalage=w_decalage, w_scale=w_scale)
    names = [n for n, r in ranges.items() if r is not None]

    # Sur une fenêtre étroite, w_scale et w_decalage sont presque dégénérés
    # (corrélation ~ -1). On optimise donc un décalage centré
    # s_c = w_decalage + (w_scale - 1) * w_c, ce qui donne la même grille
    # w_scale * (w - w_c) + w_c + s_c mais un problème bien conditionné.
    centered = "w_decalage" in names and "w_scale" in names
    w_c = float(np.mean(wavelengths)) if centered else 0.0

    def unpack(x):
        p = dict(params); p.update(zip(names, x))
        if centered:
            p["w_decalage"] = p["w_decalage"] - (p["w_scale"] - 1) * w_c
        return p

    def model(x):
        p = unpack(x)
        return modelisation_spectrum_function(p["w_scale"] * wavelengths + p["w_decalage"], T_el=T_el,
                                              T_vib=p["T_vib"], T_rot=p["T_rot"], sigma_exp=p["sigma_exp"])

    uncertainties, corr, success, nfev = {}, None, True, 0
    if names:
        lo = np.array([ranges[n][0] for n in names], dtype=float)
        hi = np.array([ranges[n][1] for n in names], dtype=float)
        x0 = dict(params)
        if centered:
            x0["w_decalage"] = params["w_decalage"] + (params["w_scale"] - 1) * w_c
        x0 = np.clip([x0[n] for n in names], lo, hi)
        x_scale = np.maximum((hi - lo) / 10, 1e-12)
        res = least_squares(lambda x: model(x) - spectrum, x0, bounds=(lo, hi), x_scale=x_scale, method="trf")
        params.update({n: unpack(res.x)[n] for n in names})
        success, nfev = bool(res.success), int(res.nfev)
        # Covariance ~ s^2 (J^T J)^-1
        dof = max(len(spectrum) - len(names), 1)
        s2 = 2 * res.cost / dof
        try:
            # Jacobien normalisé par colonne : les paramètres ont des échelles
            # très différentes (K, nm, sans dimension).
            col = np.linalg.norm(res.jac, axis=0)
            col[col == 0] = 1.0
            Js = res.jac / col
            cov = np.linalg.pinv(Js.T @ Js) / np.outer(col, col) * s2
            if centered:
                # retour au paramétrage (w_decalage, w_scale) d'origine
                T = np.eye(len(names))
                T[names.index("w_decalage"), names.index("w_scale")] = -w_c
                cov = T @ cov @ T.T
            std = np.sqrt(np.clip(np.diag(cov), 0, None))
            uncertainties = dict(zip(names, std))
            with np.errstate(invalid="ignore", divide="ignore"):
                corr = cov / np.outer(std, std)
        except np.linalg.LinAlgError:
            pass

    best = modelisation_spectrum_function(params["w_scale"] * wavelengths + params["w_decalage"], T_el=T_el,
                                          T_vib=params["T_vib"], T_rot=params["T_rot"], sigma_exp=params["sigma_exp"])
    score = compute_score_fit(spectrum, best)
    if verbose:
        txt = " | ".join(f"{n} = {params[n]:.6g} ± {uncertainties.get(n, np.nan):.2g}" for n in names)
        print(f"least_squares | Score: {score:8.4f} | {txt}")
    return dict(score=score, T_vib=params["T_vib"], T_rot=params["T_rot"], elargissement=params["sigma_exp"],
                w_decalage=params["w_decalage"], w_scale=params["w_scale"], uncertainties=uncertainties,
                correlation=corr, free_parameters=names, success=success, nfev=nfev)

def get_best_fit_random(wavelengths, spectrum, T_el=1_000, T_vib=1_000, T_rot=1_000, n=100, T_range=(100, 10_000), verbose=False):
    """
    Get the best fit for the spectrum
    On suppose que les fonctions sont convexes... pour la trichotomie
    """
    T_min, T_max = T_range
    # On cherche la température rotationnelle
    best_score = np.inf
    best_T_el = T_el
    best_T_rot = T_rot
    
    for i in range(n):
        T_rot = np.random.uniform(T_min, T_max)
        score = compute_score_fit(spectrum, get_spectrum(wavelengths, T_el=T_el, T_vib=T_vib, T_rot=T_rot))
        if score < best_score:
            best_score = score
            best_T_el = T_el
            best_T_rot = T_rot
            if verbose:
                print(f"Iteration {i+1} : Score {score} \t T_el = {T_el:.0f} K \t T_rot = {T_rot:.0f} K")
    
    return best_score, best_T_rot

# get_best_fit_random(filtered_spectrum_target, filtered_wavelengths_target, T_el=1_000, T_rot=1_000, n=100)


#### METHODE ANALYTIQUE BRANCHE R ######## 

def get_value(x, X, Y, method="nearest", nb_points=5):
    """
    Get the value of the function at x
    """
    
    # ou moyenne autour  ???????
    # On doit prendre la valeur la plus proche de x dans X
    if method == "nearest":
        # On prend la valeur la plus proche
        index = np.abs(X - x).argmin()
        return Y[index]
    elif method == "linear":
        # On interpole linéairement
        index = np.abs(X - x).argmin()
        if index == 0:
            return Y[0]
        elif index == len(X) - 1:
            return Y[-1]
        else:
            return np.interp(x, X[index-1:index+1], Y[index-1:index+1])
    elif method == "mean":
        # on fait la moyenne des n points autour de x
        index = np.abs(X - x).argmin()
        return np.mean(Y[max(index-nb_points//2,0):min(index+nb_points//2,len(Y))])
    else:
        raise ValueError("Method must be 'nearest' or 'linear'")
    
def get_points_log_method(wavelengths_target, spectrum_target, max_J=25):
    """
    Computes the logarithmic intensity values and associated parameters for a given spectrum.
    This function calculates the energy difference between two states, converts it to a wavelength,
    and computes the logarithmic intensity values for a range of rotational quantum numbers (J).
    The results are used to analyze spectral data.
    Parameters:
    -----------
    wavelengths_target : numpy.ndarray
        Array of target wavelengths (in nm) for the spectrum.
    spectrum_target : numpy.ndarray
        Array of intensity values corresponding to the target wavelengths.
    Returns:
    --------
    J : numpy.ndarray
        Array of rotational quantum numbers.
    L : numpy.ndarray
        Array of calculated wavelengths (in nm) corresponding to the energy differences.
    X : numpy.ndarray
        Array of X values, calculated as B_C3P * J * (J + 1), where B_C3P is a constant.
    Y : numpy.ndarray
        Array of logarithmic intensity values, calculated as log(intensity * (wavelength^4) / J).
    Notes:
    ------
    - The function assumes the existence of `energy_function_C3P`, `energy_function_B3P`, and `get_value` 
      functions, which are used to compute energy levels and retrieve intensity values.
    - The constant `B_C3P` must be defined in the global scope for the function to work correctly.
    - The method parameter in `get_value` is set to "mean" for intensity calculation.
    """
    # On récupère les points pour les différentes valeurs de J pour la bande R : J2 = j-1

    J = np.arange(1, max_J+1)
    L = np.zeros(len(J))
    X = np.zeros(len(J))
    Y = np.zeros(len(J))

    v1, v2 = 0,0

    for i, j in enumerate(J):
        j1, j2 = j, j-1
        
        _,_,_,E_1 = energy_function_C3P(v=v1, j=j1)
        _,_,_,E_2 = energy_function_B3P(v=v2, j=j2)
        Delta_E = E_1 - E_2 # cm-1
        l_true = 1/Delta_E * (1e7) # (nm)  longueur d'onde
        
        intensity = get_value(l_true, wavelengths_target, spectrum_target, method="mean") # get the intensity
        # print(intensity)
        
        L[i] = l_true
        Y[i] = np.log(intensity * (l_true**4) / j)
        X[i] = B_C3P * j * (j+1) # cm-1
        
    return J, L, X, Y
        
        
def get_reg_linear(J, L, X, Y, J_range=(8, 20), certainty=0.95):
    """
    Perform a linear regression on a subset of data points and calculate related statistics.
    This function filters the input data based on the specified range of `J` values,
    performs a linear regression on the filtered data, and computes the rotational
    temperature and its uncertainty.
    Parameters:
    -----------
    J : array-like
        Array of J values (e.g., rotational quantum numbers).
    L : array-like
        Array of L values (not used in the current implementation).
    X : array-like
        Array of x-coordinates for the data points.
    Y : array-like
        Array of y-coordinates for the data points.
    J_range : tuple, optional
        A tuple specifying the range of `J` values to include in the regression
        (default is (8, 20)).
    certainty : float, optional
        The confidence level for calculating the uncertainty on the slope
        (default is 0.95).
    Returns:
    --------
    T_rot : float
        The rotational temperature (in Kelvin) calculated from the slope of the regression.
    uT_rot : float
        The uncertainty in the rotational temperature (in Kelvin).
    slope : float
        The slope of the linear regression.
    uslope : float
        The uncertainty in the slope of the linear regression.
    intercept : float
        The y-intercept of the linear regression.
    r2 : float
        The coefficient of determination (R-squared) of the regression.
    p_value : float
        The p-value for the hypothesis test on the slope.
    stderr : float
        The standard error of the regression.
    Notes:
    ------
    - The function uses the `scipy.stats.linregress` method for linear regression.
    - The uncertainty on the slope is calculated using the Student's t-distribution.
    - The rotational temperature is derived from the slope using a custom conversion
      function `cm2J` (not provided in this code snippet).
    """
    # Tracer des lignes verticales pour j_in = 8 et J_max = 20
    # Tracer des lignes verticales pour j_in = 8 et J_max = 20
    J_deb, J_fin = J_range

    mask_J = (J >= J_deb) & (J <= J_fin)

    X_reg, Y_reg = X[mask_J], Y[mask_J]

    # Régression linéaire
    from scipy.stats import linregress # https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.linregress.html

    linreg_result = linregress(X_reg, Y_reg)

    slope = linreg_result.slope
    intercept = linreg_result.intercept
    r_value = linreg_result.rvalue
    r2 = linreg_result.rvalue**2
    p_value = linreg_result.pvalue
    stderr = linreg_result.stderr


    # Calcul de l'incertitude sur la pente
    from scipy.stats import t
    tinv = lambda p, df: abs(t.ppf(p/2, df))
    ts = tinv(1-certainty, len(X_reg)-2)
    uslope = ts*linreg_result.stderr

    T_rot = cm2J(- 1 / slope) / const.k # K
    uT_rot = - T_rot * uslope / slope # K
    
    return T_rot, uT_rot, slope, uslope, intercept, r2, p_value, stderr

def compute_Trot_with_branch(wavelengths_target, spectrum_target, J_range=(8, 20), certainty=0.95, max_J=25):
    """
    Compute the rotational temperature using the R branch of the spectrum.
    Parameters:
    -----------
    spectrum_target : array-like
        The target spectrum data.
    wavelengths_target : array-like
        The target wavelengths corresponding to the spectrum.
    J_range : tuple, optional
        A tuple specifying the range of `J` values to include in the regression
        (default is (8, 20)).
    certainty : float, optional
        The confidence level for calculating the uncertainty on the slope
        (default is 0.95).
    Returns:
    --------
    T_rot : float
        The rotational temperature (in Kelvin) calculated from the slope of the regression.
    uT_rot : float
        The uncertainty in the rotational temperature (in Kelvin).
    slope : float
        The slope of the linear regression.
    uslope : float
        The uncertainty in the slope of the linear regression.
    intercept : float
        The y-intercept of the linear regression.
    r2 : float
        The coefficient of determination (R-squared) of the regression.
    p_value : float
        The p-value for the hypothesis test on the slope.
    stderr : float
        The standard error of the regression.
    """
    J_deb, J_fin = J_range
    max_J = max(max_J, J_fin)
    
    J, L, X, Y = get_points_log_method(wavelengths_target, spectrum_target, max_J=max_J)
    
    T_rot, uTrot, _, _, _, _, _, _=  get_reg_linear(J, L, X, Y, J_range=J_range, certainty=certainty)
    
    return T_rot, uTrot


### Extraction des pics

def extract_raies(spectrum, height=1e-2):
    """
    Extrait les raies d'un spectre donné.

    Parameters:
    spectrum (numpy.ndarray): Le spectre à analyser.
    height (float): La hauteur minimale des pics à détecter.

    Returns:
    numpy.ndarray: Les indices des raies détectées dans le spectre.
    """
    from scipy.signal import find_peaks
    
    peaks, _ = find_peaks(spectrum, height=height)
    return peaks


def closest_peak_distance(raie, peaks):
    """
    Calcule la distance entre une raie donnée et le pic le plus proche.

    Parameters:
    raie (float): La longueur d'onde de la raie.
    peaks (numpy.ndarray): Les longueurs d'onde des pics détectés.

    Returns:
    float: La distance à la raie la plus proche.
    """
    return np.min(np.abs(peaks - raie))


def delete_background(data, zone_background=(338, 341)):
    """
    Removes the background signal from the provided data and normalizes the result.
    This function calculates the mean value of the signal within a specified background zone
    and subtracts it from the signal. The resulting data is then normalized by dividing 
    all values by the maximum value in the signal.
    Parameters:
    -----------
    data : numpy.ndarray
        A 2D array where the first column represents the x-axis (e.g., energy or wavelength)
        and the second column represents the y-axis (e.g., intensity or signal).
    zone_background : tuple of two floats, optional
        A tuple specifying the range (min, max) of the background zone on the x-axis.
        The default is (338, 341).
    Returns:
    --------
    numpy.ndarray
        A 2D array with the same shape as the input `data`, where the background signal
        has been removed and the data has been normalized.
    """
    
    data = data.copy()
    filtre_zone_background = (zone_background[0] < data[:,0]) & (data[:,0] < zone_background[1])
    background = data[filtre_zone_background, 1].mean()
    data[:, 1] -= background
    
    # Normalisation
    data[:, 1] /= data[:, 1].max()
    return data


def find_index_primary_peaks(wavelengths, spectrum, height=0.01, distance=100, w_sec_peak=333.82):
    """Find the indices of the primary and secondary peaks in a spectrum.

    Args:
        wavelengths (np.ndarray): Array of wavelengths corresponding to the spectrum.
        spectrum (np.ndarray): Array of intensity values representing the spectrum.
        height (float, optional): Minimum height of the peaks. Defaults to 0.01.
        distance (int, optional): Minimum distance between peaks. Defaults to 100.
        w_sec_peak (float, optional): Wavelength of the secondary peak. Defaults to 333.82.

    Returns:
        tuple: Indices of the primary and secondary peaks in the spectrum.
    """
    from scipy.signal import find_peaks
    
    peaks, _ = find_peaks(spectrum, height=height, distance=distance)
    primary_peak = np.argmax(spectrum)
    secondary_peak = peaks[np.abs(wavelengths[peaks]-w_sec_peak).argmin()] # La longueur d'onde de la transition v'=1->v''=1 est de 333.82 nm
    return primary_peak, secondary_peak



