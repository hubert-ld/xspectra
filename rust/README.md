# xspectra-core

Cœur Rust optionnel de [xspectra](../README.md) : liste de raies du second
système positif de N₂, synthèse de spectres (profils tronqués à ±8σ) et
ajustement par descente par coordonnées entièrement en Rust.

```bash
pip install ./rust          # nécessite une chaîne Rust (rustup)
```

xspectra l'utilise automatiquement s'il est installé ; sinon il retombe sur
l'implémentation numpy. `XSPECTRA_BACKEND=numpy` force numpy.
