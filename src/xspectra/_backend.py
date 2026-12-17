"""
Choix du moteur de calcul : cœur Rust (`xspectra_core`, optionnel) ou numpy.

- par défaut ("auto") : Rust s'il est installé, sinon numpy ;
- variable d'environnement XSPECTRA_BACKEND=numpy|rust|auto ;
- ou xspectra.set_backend("numpy") en cours de session.
"""
import os

try:
    import xspectra_core as core
except ImportError:  # extension non compilée : repli numpy
    core = None

_backend = os.environ.get("XSPECTRA_BACKEND", "auto").lower()


def set_backend(name):
    """Choisit le moteur : "auto", "rust" ou "numpy"."""
    global _backend
    name = name.lower()
    if name not in ("auto", "rust", "numpy"):
        raise ValueError("backend must be 'auto', 'rust' or 'numpy'")
    if name == "rust" and core is None:
        raise ImportError("xspectra_core n'est pas installé (pip install ./rust)")
    _backend = name


def get_backend():
    """Moteur effectivement utilisé : "rust" ou "numpy"."""
    return "rust" if (core is not None and _backend != "numpy") else "numpy"


def use_rust():
    return core is not None and _backend != "numpy"
