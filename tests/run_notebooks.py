"""Execute every tutorial notebook without changing its saved cells or outputs."""

import os
from pathlib import Path
import tempfile

import nbformat
from nbclient import NotebookClient


ROOT = Path(__file__).resolve().parents[1]
NOTEBOOKS = ROOT / "Notebooks"


def main() -> int:
    failures = []
    with tempfile.TemporaryDirectory(prefix="conic-notebooks-") as cache:
        os.environ["MPLBACKEND"] = "Agg"
        os.environ["MPLCONFIGDIR"] = str(Path(cache) / "matplotlib")
        os.environ["XDG_CACHE_HOME"] = str(Path(cache) / "xdg")
        os.environ["IPYTHONDIR"] = str(Path(cache) / "ipython")
        os.environ["JUPYTER_RUNTIME_DIR"] = str(Path(cache) / "jupyter")

        for path in sorted(NOTEBOOKS.glob("*.ipynb")):
            print(f"RUN  {path.name}", flush=True)
            notebook = nbformat.read(path, as_version=4)
            client = NotebookClient(
                notebook,
                timeout=180,
                kernel_name="python3",
                resources={"metadata": {"path": str(ROOT)}},
            )
            try:
                client.execute()
            except Exception as error:
                details = next(
                    (
                        (index, output.get("ename"), output.get("evalue"))
                        for index, cell in enumerate(notebook.cells)
                        for output in cell.get("outputs", [])
                        if output.get("output_type") == "error"
                    ),
                    (None, type(error).__name__, str(error).splitlines()[-1]),
                )
                print(f"FAIL {path.name}: cell {details[0]}: {details[1]}: {details[2]}", flush=True)
                failures.append(path.name)
            else:
                print(f"PASS {path.name}", flush=True)

    print(f"{len(list(NOTEBOOKS.glob('*.ipynb'))) - len(failures)} passed; {len(failures)} failed")
    return bool(failures)


if __name__ == "__main__":
    raise SystemExit(main())
