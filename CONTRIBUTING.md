# Contributing to OffPath

A useful issue includes a minimal public input or finite Fourier model, the exact command, dependency versions, the expected physical convention and an observed discrepancy. Please check the right to redistribute any raw calculation.

For a new material case, report its source, primitive basis, force-constant settings, path endpoints, NAC treatment and signed-frequency threshold. Include an independent check with Phonopy and retain cases where the effect disappears under a model change.

For a numerical change, include a regression test against an analytical value or an independent implementation. Any proof optimization must return an inconclusive outcome if it cannot enclose the requested quantity.

```sh
python -m pip install -e ".[phonopy,proof,dev]"
python -m pytest -q
ruff check src tests research
ruff format --check src tests research
```

Run `python research/replay.py` after changes to the verifier. Keep model regeneration separate from proof replay so reviewers can compare the same mathematical input. See the [data protocol](data/README.md) for regeneration commands.
