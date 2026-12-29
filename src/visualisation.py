"""Cartographic helpers for publication-quality maps.

Maps are drawn in the processing CRS (UTM 31N) so the scale bar is exact.
Graticule tick labels are given in geographic degrees, computed by
transforming each tick position along the map edge.
"""
from __future__ import annotations

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrow, Patch
from pyproj import Transformer

from . import config as C

AUTHOR = "O. E. Agber"
mpl.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 12,
    "axes.titleweight": "bold",
    "savefig.dpi": 300,
    "figure.dpi": 110,
})

WATER_PERM = "#1f4e79"
FLOOD = "#e8412c"
FLOOD_ALT = "#00c8ff"
LAND = "#f2efe9"


def raster_extent(transform, shape_):
    """Matplotlib ``extent`` (left, right, bottom, top) for a north-up grid."""
    left, top = transform.c, transform.f
    right = left + transform.a * shape_[1]
    bottom = top + transform.e * shape_[0]
    return (left, right, bottom, top)


def _fs(obj, key, base):
    """Font size for ``key``: ``base`` times the figure's text scale (set by map_frame)."""
    fig = obj.figure if hasattr(obj, "figure") and obj.figure is not None else obj
    return base * getattr(fig, "_text_scale", 1.0)


def add_north_arrow(ax, x=0.975, y=0.80, size=0.13):
    """Simple north arrow: arrow pointing up with an 'N' above it."""
    ax.annotate("", xy=(x, y + size), xytext=(x, y), xycoords="axes fraction",
                arrowprops=dict(facecolor="black", edgecolor="black", width=2.5, headwidth=8, headlength=8),
                zorder=20)
    ax.text(x, y + size + 0.015, "N", transform=ax.transAxes, ha="center", va="bottom",
            fontsize=_fs(ax, "north", 10), fontweight="bold", zorder=20)


def add_scalebar(ax, location="lower left"):
    from matplotlib_scalebar.scalebar import ScaleBar

    ax.add_artist(ScaleBar(1, units="m", location=location, box_alpha=0.75,
                           length_fraction=0.18, font_properties={"size": _fs(ax, "scalebar", 8)}, border_pad=0.6))


def add_graticule(ax, crs=C.CRS_PROC, step=0.2, fmt="{:.1f}°"):
    """Label x/y axes in degrees although the map is drawn in projected metres."""
    to_geo = Transformer.from_crs(crs, "EPSG:4326", always_xy=True)
    to_prj = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    lon0, lat_b = to_geo.transform(x0, y0)
    lon1, _ = to_geo.transform(x1, y0)
    _, lat_t = to_geo.transform(x0, y1)
    lons = np.arange(np.ceil(lon0 / step) * step, lon1, step)
    lats = np.arange(np.ceil(lat_b / (step / 2)) * (step / 2), lat_t, step / 2)
    xt = [to_prj.transform(lo, lat_b)[0] for lo in lons]
    yt = [to_prj.transform(lon0, la)[1] for la in lats]
    ax.set_xticks(xt)
    ax.set_xticklabels([fmt.format(lo) + "E" for lo in lons], fontsize=_fs(ax, "tick", 7))
    ax.set_yticks(yt)
    ax.set_yticklabels([fmt.format(la) + "N" for la in lats], fontsize=_fs(ax, "tick", 7))
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.grid(color="grey", lw=0.3, alpha=0.5, ls=":")
    ax.tick_params(length=2)


def add_footer(fig, sources: str, crs_text: str = "CRS: WGS 84 / UTM zone 31N (EPSG:32631); graticule in geographic degrees", y=0.012):
    import textwrap
    fsz = _fs(fig, "footer", 6.5)
    # keep the source text clear of the author credit on the right (about 72 % of the width)
    max_chars = int(fig.get_size_inches()[0] * 0.72 * 72 / (fsz * 0.55))
    data = "\n".join(textwrap.fill(part, max_chars, subsequent_indent="  ")
                     for part in f"Data: {sources}".split("\n"))
    fig.text(0.012, y, f"{crs_text}\n{data}", fontsize=fsz, ha="left", va="bottom", color="#333")
    fig.text(0.988, y, f"Map: {AUTHOR}, 2026\nLagos Sentinel-1 flood mapping", fontsize=_fs(fig, "footer", 6.5),
             ha="right", va="bottom", color="#333")


def map_frame(bounds, title, subtitle=None, width=13.0, top_in=0.85, bottom_in=1.35, text_scale=1.0,
              title_scale=None):
    """Figure whose height follows the map aspect ratio; returns (fig, ax).

    Space is reserved above the map for title/subtitle and below it for the
    legend and the source/CRS footer. ``text_scale`` enlarges all map text
    (legend, footer, graticule, scale bar, subtitle); use it with a smaller
    ``width`` so that text stays legible when the map is printed at page width.
    """
    x0, y0, x1, y1 = bounds
    left_f, right_f = 0.045 * max(1.0, text_scale * 13.0 / width), 0.012
    map_w = width * (1 - left_f - right_f)
    map_h = map_w * (y1 - y0) / (x1 - x0)
    height = map_h + top_in + bottom_in
    fig = plt.figure(figsize=(width, height))
    fig._text_scale = text_scale
    ts = title_scale if title_scale is not None else text_scale
    ax = fig.add_axes([left_f, bottom_in / height, 1 - left_f - right_f, map_h / height])
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect("equal")
    ax.set_facecolor("white")
    fig.text(left_f, 1 - 0.28 / height, title, fontsize=13 * ts, fontweight="bold", ha="left", va="top")
    if subtitle:
        fig.text(left_f, 1 - (0.28 + 0.30 * ts) / height, subtitle, fontsize=8.5 * text_scale, ha="left", va="top",
                 color="#444", linespacing=1.3)
    fig._map_bottom_in = bottom_in
    return fig, ax


def fade_outside(ax, aoi_proj, bounds, alpha=0.65, color="white"):
    """Wash out everything outside the study-area polygon (projected CRS)."""
    import geopandas as gpd
    from shapely.geometry import box

    outside = box(*bounds).difference(aoi_proj.union_all())
    gpd.GeoSeries([outside], crs=aoi_proj.crs).plot(ax=ax, color=color, alpha=alpha, lw=0, zorder=4)


def finish_map(fig, ax, sources, legend_handles=None, legend_title=None, ncol=3,
               north=True, scalebar=True, graticule=True, legend_loc=None):
    ax.set_xlabel("")
    ax.set_ylabel("")
    if graticule:
        add_graticule(ax)
    if north:
        add_north_arrow(ax)
    if scalebar:
        add_scalebar(ax)
    if legend_handles:
        h = fig.get_size_inches()[1]
        off = 0.22 * getattr(fig, "_text_scale", 1.0)
        ax.legend(handles=legend_handles, loc="upper left", bbox_to_anchor=(0.0, -off / (ax.get_position().height * h)),
                  ncol=ncol, fontsize=_fs(fig, "legend", 7.5), title=legend_title,
                  title_fontsize=_fs(fig, "legend", 8), frameon=False,
                  handlelength=1.6, columnspacing=1.6, alignment="left")
    add_footer(fig, sources)


def bottom_colorbar(fig, ax, mappable, label, x0=0.62, width=0.3, extend="neither"):
    """Horizontal colour bar placed in the margin below the map (never over map content)."""
    pos = ax.get_position()
    h = fig.get_size_inches()[1]
    ts = getattr(fig, "_text_scale", 1.0)
    y = pos.y0 - (0.55 * ts) / h
    cax = fig.add_axes([x0, y, width, 0.07 / h * ts])
    cb = fig.colorbar(mappable, cax=cax, orientation="horizontal", extend=extend)
    cb.set_label(label, fontsize=_fs(fig, "legend", 7))
    cb.ax.xaxis.set_label_position("top")
    cb.ax.tick_params(labelsize=_fs(fig, "tick", 6.5))
    return cb


def save(fig, name, outdir=C.OUT_MAPS, pdf=True):
    png = outdir / f"{name}.png"
    fig.savefig(png, dpi=300)
    if pdf:
        fig.savefig(outdir / f"{name}.pdf")
    plt.close(fig)
    return png


def patch(color, label, **kw):
    return Patch(facecolor=color, edgecolor=kw.pop("edgecolor", "none"), label=label, **kw)


def plot_boundary(ax, gdf, **kw):
    style = dict(facecolor="none", edgecolor="black", linewidth=0.8)
    style.update(kw)
    gdf.boundary.plot(ax=ax, color=style["edgecolor"], linewidth=style["linewidth"],
                      linestyle=style.get("linestyle", "-"), zorder=style.get("zorder", 10))


def binary_cmap(color):
    return mpl.colors.ListedColormap([(0, 0, 0, 0), color])
