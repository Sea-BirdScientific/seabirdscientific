"""Checks the example notebooks in notebooks/

Each notebook must be committed with its outputs cleared (see the PR template), and must run
top to bottom, so an API change that breaks an example fails the tests. The notebooks run in
memory, so the committed files are never changed.
"""

import asyncio
import json
from pathlib import Path

import pytest

NOTEBOOK_DIR = Path(__file__).parent.parent / "notebooks"
NOTEBOOKS = sorted(NOTEBOOK_DIR.glob("*.ipynb"))

# Generous, so a slow CI runner doesn't fail a notebook that works
CELL_TIMEOUT_SECONDS = 600


def test_notebooks_exist():
    assert NOTEBOOKS, f"no notebooks found in {NOTEBOOK_DIR}"


@pytest.mark.parametrize("notebook", NOTEBOOKS, ids=lambda path: path.name)
def test_notebook_outputs_cleared(notebook: Path):
    cells = json.loads(notebook.read_text(encoding="utf-8")).get("cells", [])
    uncleared = [
        number
        for number, cell in enumerate(cells, start=1)
        if cell.get("cell_type") == "code"
        and (cell.get("outputs") or cell.get("execution_count") is not None)
    ]
    assert not uncleared, (
        f"{notebook.name} has outputs or execution counts in cells "
        f"{', '.join(map(str, uncleared))}. Clear all outputs before committing."
    )


@pytest.mark.parametrize("notebook", NOTEBOOKS, ids=lambda path: path.name)
def test_notebook_executes(notebook: Path):
    # The notebooks extra is in the dev group, but the core tests shouldn't need it
    nbclient = pytest.importorskip("nbclient")
    nbformat = pytest.importorskip("nbformat")

    contents = nbformat.read(notebook, as_version=4)
    client = nbclient.NotebookClient(
        contents,
        timeout=CELL_TIMEOUT_SECONDS,
        kernel_name="python3",
        # The notebooks open example_data/ with relative paths
        resources={"metadata": {"path": str(NOTEBOOK_DIR)}},
    )
    # zmq needs a selector event loop. Windows defaults to the Proactor loop, where zmq warns
    # and starts a helper thread that can keep pytest from exiting. Selector is already the
    # default elsewhere. Raises CellExecutionError, with the failing cell and its traceback,
    # if a cell fails.
    with asyncio.Runner(loop_factory=asyncio.SelectorEventLoop) as runner:
        runner.run(client.async_execute())
