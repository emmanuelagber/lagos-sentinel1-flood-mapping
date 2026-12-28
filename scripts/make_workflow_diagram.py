"""Draw the processing workflow as a static figure (outputs/figures/workflow_diagram.png/.pdf).

GitHub renders the Mermaid version in README.md / docs/methodology.md; this static
version is used in the PDF report, where Mermaid is not rendered.
"""
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "figures"

C_DATA, C_PROC, C_OUT, C_QA = "#dbe9f6", "#f3efe6", "#fde0d2", "#e5f2e0"

# (key, x, y, text, colour)   - coordinates in axis units (0-100 x, 0-60 y)
BOXES = [
    ("screen", 50, 56, "Archive screening (STAC): 3 documented Lagos flood events\nselect by acquisition on documented flood day + same-track pre-image", C_PROC),
    ("s1", 50, 48, "Sentinel-1 RTC γ⁰ VV/VH from GRD (provider; Planetary Computer)\nS1D orbit 95: 18 Jun · 30 Jun 05:29 UTC · 12 Jul 2026", C_DATA),
    ("grid", 50, 40.5, "Common 10 m grid (EPSG:32631) · validity mask\nLee 5×5 filter (linear power) · γ⁰ → dB · ΔVV", C_PROC),
    ("otsu", 50, 33, "Split-based Otsu thresholds per image/polarisation\n(256 px tiles, Ashman D ≥ 2, top 200 tiles)", C_PROC),
    ("rule", 50, 25.5, "Change detection: water(post) ∧ ¬water(pre) ∧ ΔVV < −3 dB\n∧ ¬reference water ∧ slope ≤ 5° ∧ patch ≥ 8 px", C_PROC),
    ("ref", 11.5, 25.5, "JRC GSW v1.3 (occ. ≥ 80 %)\n+ ESA WorldCover 2021 water\n→ reference-water mask", C_DATA),
    ("dem", 88.5, 25.5, "Copernicus DEM GLO-30\n→ slope (Horn), elevation,\ndistance to water", C_DATA),
    ("flood", 50, 18, "New open surface water, 30 June 2026 (raster + polygons)", C_OUT),
    ("sens", 12, 9, "Sensitivity\n20-config grid +\none-at-a-time", C_QA),
    ("cons", 31, 9, "Consistency\nVV vs VH · 12 Jul\npersistence", C_QA),
    ("expo", 50, 9, "Exposure (overlap)\npopulation · buildings ·\nroads + ranges", C_OUT),
    ("terr", 69, 9, "Terrain analysis\nelevation · slope ·\ndistance to water", C_OUT),
    ("val", 88, 9, "Validation design\nclassifier vs JRC ·\npress plausibility", C_QA),
    ("maps", 50, 1.5, "10 publication maps · statistics tables · report", C_OUT),
]
EDGES = [("screen", "s1"), ("s1", "grid"), ("grid", "otsu"), ("otsu", "rule"), ("ref", "rule"), ("dem", "rule"),
         ("rule", "flood"), ("flood", "sens"), ("flood", "cons"), ("flood", "expo"), ("flood", "terr"), ("flood", "val"),
         ("sens", "maps"), ("cons", "maps"), ("expo", "maps"), ("terr", "maps"), ("val", "maps")]


def main():
    fig, ax = plt.subplots(figsize=(11, 7.2))
    ax.set_xlim(0, 100); ax.set_ylim(-2, 60); ax.axis("off")
    pos, size = {}, {}
    for key, x, y, text, col in BOXES:
        small = key in ("sens", "cons", "expo", "terr", "val", "ref", "dem")
        w = 17 if small else (48 if key not in ("maps",) else 44)
        if key in ("ref", "dem"):
            w = 22
        h = 6.2 if small else 5.2
        if key == "maps" or key == "flood":
            h = 3.4
        ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.25,rounding_size=0.8",
                                    fc=col, ec="#444", lw=0.8))
        ax.text(x, y, text, ha="center", va="center", fontsize=7.6 if small else 8.2)
        pos[key], size[key] = (x, y), (w, h)
    for a, b in EDGES:
        (xa, ya), (xb, yb) = pos[a], pos[b]
        (wa, ha), (wb, hb) = size[a], size[b]
        if a in ("ref", "dem"):
            start = (xa + (wa / 2 if xb > xa else -wa / 2), ya)
            end = (xb + (-size[b][0] / 2 if xb > xa else size[b][0] / 2), yb)
        else:
            start, end = (xa, ya - ha / 2 - 0.3), (xb, yb + hb / 2 + 0.3)
        ax.annotate("", xy=end, xytext=start, arrowprops=dict(arrowstyle="-|>", color="#333", lw=0.8, shrinkA=0, shrinkB=0))
    handles = [plt.Rectangle((0, 0), 1, 1, fc=c, ec="#444", lw=0.6) for c in (C_DATA, C_PROC, C_OUT, C_QA)]
    ax.legend(handles, ["input data", "processing", "products / analysis", "uncertainty & validation"],
              loc="upper left", fontsize=7.5, frameon=False, bbox_to_anchor=(0.0, 1.0))
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"workflow_diagram.{ext}", dpi=300, bbox_inches="tight")
    print("wrote", OUT / "workflow_diagram.png")


if __name__ == "__main__":
    main()
