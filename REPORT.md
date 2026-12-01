# Repository modernization report

Updated: 2026-12-01. This report supersedes the initial audit committed as `f90e64a`. The migration below is in the working tree; it has not been committed or pushed.

## Dependency setup

- The project now targets CPython 3.13 through `.python-version` and `pyproject.toml` (`requires-python = ">=3.13,<3.14"`). The local uv environment uses Python 3.13.15.
- `pyproject.toml` is the single package definition. It installs `src/conics/` with setuptools in editable mode. The obsolete `setup.py` was removed.
- Runtime dependencies are NumPy, Matplotlib, SymPy, and IPython. `ipykernel` and `nbclient` are in the development dependency group for notebook checks. `uv.lock` records the exact resolved environment. The versions tested here are NumPy 2.5.5, Matplotlib 3.11.2, SymPy 1.14.0, IPython 9.19.1, ipykernel 7.4.0, and nbclient 0.11.0.
- The package source moved from `conics/` to `src/conics/`, and the old `Testing/conic_test.py` was replaced by `tests/test_conic.py`. Imports continue to use `conics`.
- `Resources/`, PyCharm settings, virtual environments, caches, and generated build metadata remain local through `.gitignore`. No books or research files were deleted.

For a clean checkout, use `uv sync`. See the [uv project guide](https://docs.astral.sh/uv/guides/projects/) for the project and lockfile model.

## Tests

| Check | Result |
| --- | --- |
| `uv lock --check` | Passed; lockfile matches project metadata. |
| `uv run --locked python -m unittest discover -s tests -v` | 7 tests passed. |
| `uv run --locked python tests/run_notebooks.py` | 6 notebooks passed; 0 failed. |
| `uv build --out-dir /private/tmp/conic-dist` | Source distribution and wheel built successfully. |

The tests now cover factory classification across five conic types, rejection of nonquadratic and degenerate inputs, fractional coefficient normalization, zero-degree rotation, circle translation, and a plotting smoke check. This is a useful baseline, not a complete proof of mathematical correctness.

The notebook runner starts a fresh Jupyter kernel for each notebook and does not overwrite saved output. Circles, Ellipse, Hyperbolas, Parabolas, Parabolas_long, and Testing all executed successfully on Python 3.13. The long parabola notebook used removed method names; those calls were updated. Ellipse and Testing now catch the errors they intentionally demonstrate, and their stale error outputs were cleared. Other saved outputs were retained. `Notebooks/Testing.ipynb` is an exploratory notebook; the automated assertions live in `tests/`.

## Compatibility fixes

- Plotting evaluates SymPy coefficients as ordinary floating-point values before passing arrays or coordinates to NumPy and Matplotlib. This resolved the notebook failures with the modern numeric stack. Symbolic calculations outside plotting were left intact.
- `rotate(rotate_it=0)` now means a zero-degree rotation. Previously, a truthiness check silently chose the automatically calculated angle.
- Circle translation now records its new state instead of raising `AttributeError`.
- The README now documents uv commands, the `src/` and `tests/` layout, the local-only `Resources/` policy, and the corrected zero-form example `x^2 - y` for `y=x^2`.

## Remaining work and push review

- Expand regression cases for rotations, translations, symbolic edge cases, and numerical tolerances. Notebook execution verifies examples run, but it does not compare their mathematical outputs with expected results.
- Add CI for `uv lock --check`, the unit suite, notebook execution, and package build. Decide whether to strip or regenerate large saved notebook outputs before publishing changes.
- Review `sympy.sympify` input handling before accepting untrusted expressions. Confirm the intended license and add its text; the old package metadata claimed MIT without a tracked license file.
- Review the final staged diff before committing. The index initially contained exploratory notebooks and a basic test; this migration rewrites them and moves the package. A suitable commit message for the migration is `build: move conics to src and lock Python 3.13 dependencies`. Do not use `git add .` for this repository. Keep `Resources/` local and ignored. No commit or push was made as part of this migration.

The original audit, including the full inventory of the earlier Git changes, is available in commit `f90e64a`.
