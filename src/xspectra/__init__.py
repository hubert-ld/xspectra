"""
X-Spectra : analyse spectrale de plasma d'azote.

Modules :
    simulation    -- second système positif de N2, synthèse de spectres
    utils         -- traitement des données, températures, ajustements
    atom          -- identification de raies atomiques (NIST, extra [atom])
    visualization -- figures
    bin           -- interface en ligne de commande (`xspectra`)
"""
__version__ = "0.3.0.dev0"

from xspectra._backend import get_backend, set_backend  # noqa: E402,F401
