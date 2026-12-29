"""Pipeline driver: data access, provenance check, notebooks, tests, report.

Status (29 December 2026): this driver completed in a fresh clone of the repository on the
author's machine. Some inputs were already cached in that clone by two earlier interrupted runs,
and the run used the author's existing Python installation, so it is NOT a zero-cache,
clean-environment or different-machine reproduction (see docs/data_provenance.md, section 8).

    python scripts/run_all.py            # download (cached) + notebooks 01-05 + tests + PDF report

Approximate run time on a 12-thread laptop with 16 GB RAM: 60-90 min, most
of it reading the Lagos window of 12 Sentinel-1 scenes (the dry-season median alone took 20 min in a test).
"""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PY = sys.executable
steps = [
    [PY, "scripts/fetch_sentinel1.py"],
    [PY, "scripts/fetch_ancillary.py"],
    [PY, "scripts/verify_provenance.py"],
    [PY, "scripts/build_notebooks.py"],
    [PY, "-m", "pytest", "-q", "tests"],
    [PY, "scripts/make_workflow_diagram.py"],
    [PY, "scripts/build_report.py", "docs/research_report.md", "reports/final_report.pdf"],
]
for cmd in steps:
    print(">>", " ".join(cmd), flush=True)
    subprocess.run(cmd, cwd=ROOT, check=True)
print("done")
