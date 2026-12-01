# Repository audit and modernization plan

Date: 2026-12-01. This is an assessment of the local checkout, not a migration or a release. No existing source, index entry, or remote branch was changed while preparing it.

## Current state

- `main` is at `7dad747` (`Added 'rotate_it' argument`). At inspection, it matched the locally recorded `origin/main` (`+0/-0`). The remote was not fetched, so this does not establish that the server is still at that commit.
- The project is a small `conics` package with four tutorial notebooks, a `setup.py`, and no `pyproject.toml`, `.python-version`, `uv.lock`, `.gitignore`, CI configuration, or tracked license file. `setup.py` advertises Python `>=3.6` and pins NumPy `~=1.23.4`, Matplotlib `~=3.6.2`, SymPy `~=1.11.1`, and IPython `~=8.5.0`.
- The local interpreter is Python **3.13.5** and `uv` **0.12.9** is installed. The interpreter has none of those runtime dependencies installed. No Python 3.13 environment or dependency lock has been created for this repository.
- `conics/conic_factory.py` is about 1,228 lines, `conics/plotting.py` 360, and `conics/poly_dictionary.py` 102. Core geometry, plotting, and notebook display are closely coupled.

## All local Git changes reviewed

| State | Files | Assessment |
| --- | --- | --- |
| Staged additions | `Notebooks/Parabolas_long.ipynb`, `Notebooks/Testing.ipynb` | Exploratory notebooks. The long parabola notebook has 89 cells and about 1.76 million characters of saved output; trim or intentionally retain outputs before committing. `Testing.ipynb` contains a saved `ValueError` output. |
| Staged addition, deleted in working tree | `Q10.py` | The index contains an empty file; the working tree has removed it. Resolve the intent and unstage the empty file if it is not needed. |
| Staged additions | `Resources/Parabolas.wxmx`, `Resources/Polynomial Class - REF.py` | The wxMaxima worksheet is a research asset. The reference Python file imports `py_files.root_finding`, which is absent here, so it is not a runnable part of this package as checked out. |
| Staged additions | Three PDFs under `Resources/Rotations/` | Two rotation references and a “Mathematics Pages” article, about 1.2 MB together. Confirm provenance and redistribution rights before publishing them. |
| Staged addition | `Testing/conic_test.py` | Two `unittest` methods cover validation and classification, but the file appends an absolute path to this machine's `sys.path`. Its name is also missed by the default `test*.py` discovery pattern. |
| Untracked | Four PDFs directly under `Resources/` | “The Universe of Conics”, “The Universe of Quadrics”, and two Open University units. Together they are about 72 MB, with the quadrics PDF alone about 55 MB. Keep out of a public push unless distribution is authorized; prefer links and citations. |
| Untracked | `.idea/`, six `.DS_Store` files, and Python 3.9 `__pycache__/` directories in the root, `Testing/`, and `conics/` | Local editor, OS, and bytecode artifacts. Do not add them. Add ignore rules before selective staging. |

There are no unstaged modifications to tracked source files. The only unstaged tracked change is deletion of `Q10.py`. `git diff --cached --check` and `git diff --check` reported no whitespace errors. A basic keyword scan of the staged Python and notebooks found no obvious credential strings; that is not a complete secret audit.

## Validation and documentation findings

- `python3 -B -m unittest discover -s Testing -p 'conic_test.py' -v` found the staged test module but failed before any test ran: `ModuleNotFoundError: No module named 'numpy'`. Default discovery would miss it entirely. All local `.py` files parsed with Python 3.13's `ast.parse`, which checks syntax only.
- The old NumPy requirement cannot be carried unchanged into a supported Python 3.13 setup: [NumPy 2.1 first added Python 3.13 support](https://numpy.org/news/). Re-resolve all four dependencies together and test behavior, especially across NumPy's major-version change. Do not claim compatibility until the package and notebooks run.
- The README's example for `y=x^2` says to enter `x^2`; a zero-form expression should be `x^2 - y`. Its code sample omits `from conics.conic_factory import Conic`. Its installation instructions use `pip install .`, and its “Testing is required” roadmap predates the staged test. The classifiers in `setup.py` stop at Python 3.10 and declare MIT, but there is no tracked license text to verify that declaration.
- `Notebooks/Ellipse.ipynb` and staged `Notebooks/Testing.ipynb` contain saved exception outputs. These may be intentional demonstrations, but the notebooks do not label them as such. Notebook execution has not been verified on Python 3.13.
- `Conic._to_general_form_conic` uses `sympy.sympify` on an input string. If this library will process untrusted strings, review that input boundary and define a constrained grammar before exposing it through a service or web interface.

## Commit and push recommendation

**Do not commit or push the current index as one change.** It includes the deleted/empty `Q10.py`, a machine specific test path, notebooks with unreviewed saved outputs, and third-party PDFs with unconfirmed rights. A broad `git add .` would also include local artifacts and the large untracked PDFs. The local `origin/main` comparison is not a fresh remote check.

For this report alone, a suitable commit message is:

```text
docs: audit repository and plan Python 3.13 uv migration
```

Keep the report in its own commit. After cleanup, use separate commits for portable tests, vetted research materials, and the Python/uv migration. Before any push, review `git diff --cached --stat` and `git diff --cached`, run the new test and build checks, confirm rights for each included PDF, and fetch/compare the remote branch. No commit or push was made here.

## Modernization protocol

1. **Preserve and triage the present work.** Record the current status and staged diff. Decide which notebooks and research files are authored project material; link to external references where redistribution is uncertain. Remove the empty `Q10.py` index entry if accidental. Add `.gitignore` entries for `.venv/`, `__pycache__/`, `*.py[cod]`, `.DS_Store`, and local IDE state, then stage chosen paths explicitly. Keep the original checkout or a branch as a rollback point.
2. **Make Python 3.13 an explicit project target.** Introduce `pyproject.toml` with PEP 621 metadata, `requires-python = ">=3.13,<3.14"` if 3.13 is the sole supported minor version, and a build backend for the existing package layout (setuptools is the least disruptive initial choice). Declare runtime dependencies separately from notebook/test tools. Pin the interpreter request with `uv python pin 3.13`; generate and commit `uv.lock`. `uv` documents `.python-version`, project metadata, and the committed lockfile in its [project guide](https://docs.astral.sh/uv/guides/projects/).
3. **Resolve and exercise the new environment.** Replace the old narrow dependency constraints with versions whose published Python support includes 3.13; do not guess exact versions in advance. Run `uv lock`, `uv sync`, and `uv run python -m unittest discover -s tests -v` after moving/renaming the tests. Add notebook tools as a development group if they are only used for tutorials. Use `uv lock --check` and `uv run --locked ...` in CI to reject a stale lockfile, following [uv's sync guidance](https://docs.astral.sh/uv/concepts/projects/sync/).
4. **Build a useful regression suite.** Remove the absolute `sys.path` edit; install the package in the uv environment. Cover all conic types, invalid and degenerate inputs, exact coefficient parsing, rotations, translations, and boundary cases such as zero-degree rotation. Use a noninteractive Matplotlib backend for plot smoke tests. Execute the four tutorial notebooks (and any retained exploratory notebooks) in a clean environment, then decide whether to strip or intentionally regenerate their outputs.
5. **Refactor after behavior is captured.** Separate symbolic classification/transforms from plotting and IPython display, replace wildcard imports, and document public methods. Investigate parsing and floating-point tolerances with tests before changing mathematical behavior. Address `sympify` input handling if untrusted input is in scope.
6. **Refresh the public contract.** Correct the README equation and import example, provide `uv sync`/`uv run` setup and test commands, clarify supported Python versions, describe notebook status, and replace stale roadmap items with current work. Add an actual license file only after confirming the intended license. Cite external research instead of bundling material without permission.
7. **Gate future changes.** Add CI on Python 3.13 for lockfile consistency, tests, package build, and a small import/use smoke check. Review the diff and rights of binary assets before each release. A migration is complete only when a clean clone can `uv sync`, pass the suite, build, and run the documented examples and notebooks.

No dependency installation, test migration, notebook execution, source refactor, commit, or push was performed for this report.
