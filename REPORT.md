# Repository modernisation report and development roadmap

Updated: 2026-12-01. The Python 3.13 and uv migration described below has been committed (`b585004`, followed by notebook verification in `c9ee27f`). The initial audit is in `f90e64a`. This report now records the next development priorities.

## Dependency setup

- The project now targets CPython 3.13 through `.python-version` and `pyproject.toml` (`requires-python = ">=3.13,<3.14"`). The local uv environment uses Python 3.13.15.
- `pyproject.toml` is the single package definition. It installs `src/conics/` with setuptools in editable mode. The obsolete `setup.py` was removed.
- Runtime dependencies are NumPy, Matplotlib, SymPy, and IPython. `ipykernel` and `nbclient` are in the development dependency group for notebook checks. `uv.lock` records the exact resolved environment. The versions tested here are NumPy 2.5.5, Matplotlib 3.11.2, SymPy 1.14.0, IPython 9.19.1, ipykernel 7.4.0, and nbclient 0.11.0.
- The package source moved from `conics/` to `src/conics/`, and the old `Testing/conic_test.py` was replaced by `tests/test_conic.py`. Imports continue to use `conics`.
- `Resources/`, PyCharm settings, virtual environments, caches, and generated build metadata remain local through `.gitignore`. No books or research files were deleted.

For a clean checkout, use `uv sync`. See the [uv project guide](https://docs.astral.sh/uv/guides/projects/) for the project and lockfile model.

## Verification at migration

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

## Development direction

This is a personal early project worth developing as an educational tool. The aim is to help students understand how a quadratic equation describes a conic, and how rotation and translation change its equation and geometry. The library, plots, and eventual interface should expose the reasoning step by step, including exact forms when they are available.

## Development urgencies

### 1. Better plot generation

Create a coherent plotting routine shared by the conic types. The intended output has a white background, TeX-rendered mathematical labels, sensible and accessible colours, equal axis scaling, legible axes and annotations, and high-resolution export. It should show the relevant geometric features (for example, centre or vertex, axes, foci, directrices, and asymptotes) without crowding the figure. Keep the plotting style configurable so the final palette, DPI, sizes, formats, and annotation rules can be defined after examples are reviewed. Decide how TeX rendering behaves when a TeX installation is unavailable.

**First deliverable:** representative plots for circle, ellipse, parabola, and hyperbola that use the same visual language and can be compared side by side. Check their appearance on screen and in exported files, including labels, clipping, aspect ratio, and readability at teaching size.

### 2. Faster transformations with exact results

Measure rotation and translation performance on a small set of representative equations before changing the algorithms. Move routine quadratic and matrix operations toward focused exact arithmetic and closed-form formulas, with less reliance on SymPy to perform each step. Retain SymPy where it is useful for simplification, display, or independent verification. Preserve rational values and surds wherever the mathematics permits; keep the exact result separate from the floating-point values used to draw a plot. For arbitrary angles that do not have a practical exact radical form, make numerical evaluation explicit and document its precision.

**First deliverable:** a documented benchmark and regression set covering unrotated and rotated examples of each conic type. Compare classifications, transformed equations, geometric features, and histories with the current implementation, then record timing improvements without sacrificing exactness.

### 3. A student-facing learning interface

Build an interface in which a student can enter or adjust a quadratic equation, see its conic classification, inspect the graph, and apply a rotation or translation one step at a time. Show the equation, coefficient matrix, geometric features, and transformation history together so the relationship between algebra and geometry is visible. Include short explanations and opportunities to predict an outcome before revealing it. Start with a small, usable lesson flow and expand it across the conic types after trying it with learners. Choose the interface technology after sketching the lesson and interaction requirements.

**First deliverable:** an interactive prototype that takes one conic from general form to standard form, explains each step, and lets a student compare exact and plotted values.

## Supporting work

1. Expand regression cases for rotations, translations, symbolic edge cases, and numerical tolerances. Notebook execution proves examples run, but it does not check all mathematical outputs.
2. Add CI for `uv lock --check`, the unit suite, notebook execution, and package build. Decide whether large saved notebook outputs should be stripped or regenerated.
3. Review `sympy.sympify` input handling before accepting untrusted expressions, especially for the student interface. Confirm the intended license and add its text; the old package metadata claimed MIT without a tracked license file.
4. Keep `Resources/` local and ignored. Use links and citations for third-party books and articles.
