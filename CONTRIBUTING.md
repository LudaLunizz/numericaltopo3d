# Contributing

Issues and pull requests are welcome. This file is the setup and the exact
commands; the [README](README.md) says what numericaltopo3d does.

## Setup

| Path | What it is |
|---|---|
| `src/numericaltopo3d/core.py` | the solver: hex8 element, regions, filter, projection, analysis, OC, `solve()` |
| `src/numericaltopo3d/cases.py` | the four reference cases |
| `src/numericaltopo3d/__main__.py` | the command line |
| `tests/test_referee.py` | unit tests and the reference cases (`slow` marks the full runs) |
| `check.py`, `reference3d.json` | compare the four cases with `topo3d.rs` results (0.4 % band) |
| `docs/CLEAN-ROOM.md` | the clean-room record |

You need Python 3.10 or newer: `pip install -r requirements.txt pytest`.

numericaltopo3d is clean-room code (see the README). Please only contribute code you
wrote yourself from the method, not code copied or translated from other
topology-optimisation programs.

## Before you open a pull request

These are what CI runs (`.github/workflows/`):

```sh
pip install -r requirements.txt pytest
python -m pytest -q
```

## Conventions

- **GitHub Actions are pinned to a full commit SHA** with the version in a
  comment; Dependabot proposes updates.

## Issues and pull requests

Open an issue first for anything beyond a typo, saying what you want and why.
Work on a branch named `<issue number>-short-name`, and start the pull request
description with `Closes #<number>`. Wait for CI to be green; the maintainer
merges with a rebase (linear history).
