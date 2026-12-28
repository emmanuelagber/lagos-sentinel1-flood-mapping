"""Convert percent-format sources (notebooks/src/*.py) to .ipynb and execute them.

Usage:  python scripts/build_notebooks.py [01 02 ...]   (default: all)

Cells are delimited by ``# %%`` (code) and ``# %% [markdown]`` (markdown,
each line prefixed with ``# ``).  Executed notebooks are written to
``notebooks/`` with their outputs so they can be read on GitHub.
"""
import sys
from pathlib import Path

import nbformat
from nbconvert.preprocessors import ExecutePreprocessor

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "notebooks" / "src"
OUT = ROOT / "notebooks"


def parse(path: Path) -> nbformat.NotebookNode:
    nb = nbformat.v4.new_notebook()
    nb.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
    cells, kind, buf = [], None, []

    def flush():
        if kind is None:
            return
        text = "\n".join(buf).strip("\n")
        if not text:
            return
        if kind == "md":
            text = "\n".join(l[2:] if l.startswith("# ") else l.lstrip("#") for l in text.splitlines())
            cells.append(nbformat.v4.new_markdown_cell(text))
        else:
            cells.append(nbformat.v4.new_code_cell(text))

    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("# %%"):
            flush()
            kind, buf = ("md" if "[markdown]" in line else "code"), []
        else:
            buf.append(line)
    flush()
    nb.cells = cells
    return nb


def main(selected):
    for src in sorted(SRC.glob("*.py")):
        if selected and not any(src.name.startswith(s) for s in selected):
            continue
        nb = parse(src)
        print(f"executing {src.name} ...", flush=True)
        ep = ExecutePreprocessor(timeout=7200, kernel_name="python3")
        ep.preprocess(nb, {"metadata": {"path": str(OUT)}})
        out = OUT / (src.stem + ".ipynb")
        nbformat.write(nb, out)
        print(f"  -> {out.relative_to(ROOT)}")


if __name__ == "__main__":
    main(sys.argv[1:])
