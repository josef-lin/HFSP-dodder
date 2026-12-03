# Project Overview
I am working on recovering dodder growth trajectories from images. From the images (which are not yet available) I will use machine learning to eventually see if the dodder has a smelling mechanism.

I am also working on a PDE model for the growth trajectory of dodder, balancing calcium ion transport with growth mechanics.

## Environment & Key Commands
### Python
- Environment: `venv` (dependencies in `requirements.txt`) — always run commands via `.venv/bin/python`
  - Setup: `python -m venv .venv && .venv/bin/pip install -r requirements.txt`
- Run tests: `pytest` (single file: `pytest tests/test_file.py`)
- Lint & format: `ruff check . && ruff format --check .` (or `flake8` / `black`)
- Typecheck: `mypy src/`

### MATLAB (Headless / CLI Mode)
- Always run MATLAB in batch/headless mode over SSH (never launch the GUI):
  `matlab -batch "run('scripts/main.m')"`
- Run MATLAB unit tests:
  `matlab -batch "results = runtests('tests'); assertSuccess(results);"`
- Toolbox dependencies: none currently (base MATLAB only)

## Architecture & Directory Map
- `src/` — Analysis notebooks and experiments
  - `src/image-processing/image-processing.ipynb` — image processing of dodder photos
  - `src/data-reconstruction/data-reconstruction.ipynb` — growth-trajectory (centreline / 3D) reconstruction
  - `src/data-reconstruction/probability-reconstruction.ipynb` — probabilistic reconstruction
- `data/` — Datasets, test images, and MATLAB helper scripts (tracked in git; do not commit large binary or `.mat` files)
  - `data/synthetic/` — MATLAB synthetic curve generators (`synthetic_curve.m`, `test_curve.m`)
  - `data/test-images/` — sample camera and iPhone test images
- `requirements.txt` — Python dependencies

## Git & Workflow Rules (CRITICAL)
- NEVER edit files, commit, or push directly on `main` or `master`.
- Before modifying any files, check `git branch --show-current`. If on `main`, create a feature branch (`git checkout -b feat/short-description`) first.
- Do not commit large data files (`.mat`, `.csv`, `.h5`, `.parquet`), figures, or temporary outputs unless explicitly requested.

## Coding Conventions
### Python
- Use Python 3.10+ type hints on all function signatures and clear docstrings (NumPy or Google style).
- Vectorize operations with NumPy/SciPy/pandas rather than writing slow Python `for` loops over arrays.
- Manage file paths with `pathlib.Path`, never hardcoded OS-specific strings.

### MATLAB
- Prefer functions (`function out = my_func(in)`) over loose scripts so workspaces stay isolated and testable.
- Preallocate arrays before loops and vectorize matrix operations where possible.
- Never use `clear all` or `close all` inside reusable functions (use `clearvars` sparingly only in top-level scripts).
