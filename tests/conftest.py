import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
DATA = ROOT / "examples" / "data" / "temperature_analysis"

import pytest  # noqa: E402

from xspectra import _backend  # noqa: E402

BACKENDS = ["numpy"] + (["rust"] if _backend.core is not None else [])


@pytest.fixture(params=BACKENDS, autouse=True)
def backend(request):
    """Chaque test tourne avec numpy et, s'il est installé, avec le cœur Rust."""
    old = _backend._backend
    _backend.set_backend(request.param)
    yield request.param
    _backend._backend = old
