# Project Overview
I am working on recovering dodder growth trajectories from images. From the images (which are not yet available) I will use machine learning to eventually see if the dodder has a smelling mechanism.

I am also working on a PDE model for the growth trajectory of dodder, balancing calcium ion transport with growth mechanics.

## Environment & Key Commands
### Python
- Environment: the conda environment **`dodder`** (`/zfs/users/jyylin/jyylin/anaconda3/envs/dodder`; dependencies in `requirements.txt`). Always run Python commands through it, e.g. `conda run -n dodder python script.py`, `conda run -n dodder pytest`. Never install into `base` or create a separate `.venv`.
  - Install/update dependencies: `conda run -n dodder pip install -r requirements.txt`
- Run tests: `conda run -n dodder pytest` (single file: `conda run -n dodder pytest tests/test_file.py`)
- Lint & format: `conda run -n dodder ruff check . && conda run -n dodder ruff format --check .`
- Typecheck: `conda run -n dodder mypy src/`

### MATLAB (Headless / CLI Mode)
- Always run MATLAB in batch/headless mode over SSH (never launch the GUI):
  `matlab -batch "run('scripts/main.m')"`
- Run MATLAB unit tests:
  `matlab -batch "results = runtests('tests'); assertSuccess(results);"`
- Toolbox dependencies: none currently (base MATLAB only)
- MATLAB files are kept as plain-text `.m` (Live Script plain-text format is fine), but strip the `%[appendix]` output block and inline `%[output:...]` tags before committing — they embed base64 figures.

### LaTeX (writeups)
- Writeups are primarily edited and compiled on **Overleaf**; match its default setup: **pdfLaTeX** on a recent TeX Live, built via `latexmk`.
- Build locally (from the writeup's folder):
  `latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex` (clean: `latexmk -c`)
  - Fallback if `latexmk` is unavailable: `pdflatex main.tex` (run twice; add `bibtex main` / `biber main` in between if there is a bibliography).
  - The local TeX install on this server is incomplete (e.g. `cleveref` missing), so a failed local build due to a missing package is not a bug in the document — Overleaf is the reference build.
- Do not switch engines (XeLaTeX/LuaLaTeX) or add packages that need `-shell-escape` without asking.

## Architecture & Directory Map
- `src/` — Analysis notebooks and experiments
  - `src/image-processing/image-processing.ipynb` — image processing of dodder photos
  - `src/data-reconstruction/data-reconstruction.ipynb` — growth-trajectory (centreline / 3D) reconstruction
  - `src/data-reconstruction/probability-reconstruction.ipynb` — probabilistic reconstruction
- `data/` — Datasets, test images, and MATLAB helper scripts (tracked in git; do not commit large binary or `.mat` files)
  - `data/synthetic/` — MATLAB synthetic curve generators (`synthetic_curve.m`, `test_curve.m`)
  - `data/test-images/` — sample camera and iPhone test images
- `matlab/` — MATLAB code for the PDE growth model
  - `matlab/tipGrowth1d.m` — 1-D tip-growth model on the active growth region (deformation gradient + calcium transport); `model = 1` root calcium uptake, `model = 2` initial calcium reserve; writes figures to `Model-1/` / `Model-2/` (gitignored)
  - `matlab/tipBoundaryCode1d.m` — 1-D moving-boundary calcium-dependent growth model (MOL + finite differences + `ode15s`); writes figures to `Moving-Boundary-Model/` (gitignored)
- `latex/` — LaTeX writeups, one self-contained folder per document (each synced with an Overleaf project)
  - `latex/pde-model/main.tex` — coupled calcium transport and tip growth model (1-D tip-growth Models 1 & 2, moving-boundary model, numerics, results)
  - Figures for a writeup live in `latex/<doc>/images/<model>/` as vector PDFs exported from MATLAB. Only commit the figures the `.tex` actually `\includegraphics`; to refresh them, rerun the MATLAB script and copy the regenerated PDFs from `matlab/<model>/` into `images/<model>/`.
- `requirements.txt` — Python dependencies

## Git & Workflow Rules (CRITICAL)
- NEVER edit files, commit, or push directly on `main` or `master`.
- Before modifying any files, check `git branch --show-current`. If on `main`, create a feature branch (`git checkout -b feat/short-description`) first.
- Do not commit large data files (`.mat`, `.csv`, `.h5`, `.parquet`), figures, or temporary outputs unless explicitly requested. Exception: figure PDFs a LaTeX writeup includes (`latex/<doc>/images/`) may be committed so the document builds.

## Coding Conventions
### Python
- Use Python 3.10+ type hints on all function signatures and clear docstrings (NumPy or Google style).
- Vectorize operations with NumPy/SciPy/pandas rather than writing slow Python `for` loops over arrays.
- Manage file paths with `pathlib.Path`, never hardcoded OS-specific strings.

### MATLAB
- Prefer functions (`function out = my_func(in)`) over loose scripts so workspaces stay isolated and testable.
- Preallocate arrays before loops and vectorize matrix operations where possible.
- Never use `clear all` or `close all` inside reusable functions (use `clearvars` sparingly only in top-level scripts).

### LaTeX
- Each document's entry point is `main.tex`; larger documents split sections into `sections/*.tex` via `\input`.
- Use AMS packages (`amsmath`, `amssymb`, `amsthm`) and `\begin{equation}` / `align` — never `$$ ... $$` or `eqnarray`.
- Cross-reference with `cleveref` (`\cref`, `\Cref` at sentence start); load it after `hyperref` if both are used. Label prefixes: `eq:`, `fig:`, `tab:`, `sec:`, `thm:`, `lem:`.
- Only number/label equations that are referenced or central; use `equation*` / `align*` otherwise. Use `\boxed{}` only for key governing equations.
- Typeset multi-letter (word) subscripts upright: `C_{\mathrm{crit}}`, `k_{\mathrm{tip}}`. Whatever differential style a document uses (`dt` vs `\mathrm{d}t`), keep it consistent.
- Keep notation consistent with the model (e.g. `S_0` reference coordinate, `s` current coordinate, `\gamma` deformation gradient, `C` calcium concentration, `K_C` half-saturation constant); define repeated symbols as macros in the preamble rather than retyping.
- Use British spelling, matching existing writeups (discretisation, parameterised).
- Write one sentence per line so git diffs stay readable.
- Figures: vector PDFs via `\includegraphics` with `subcaption` for panels; every figure/table has a `\caption` and `\label` and is referenced in the text.
- References: BibTeX/biblatex `.bib` file next to `main.tex`; cite with `\cite`, never hand-written reference lists.
- Do not commit compiled PDFs or build artefacts (`.aux`, `.log`, `.synctex.gz`, …); these are gitignored.
