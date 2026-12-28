"""Pipeline driver: data access, provenance check, notebooks, tests, report.

Status: every step below has been run individually; a fresh-clone pass of this driver failed once
(strile read error, since hardened) and has NOT yet
been run end to end in a single pass from a fresh clone.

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
