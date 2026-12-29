"""Render a Markdown document to a print-styled HTML file and a PDF.

Usage:  python scripts/build_report.py docs/research_report.md reports/final_report.pdf

The PDF is printed by a headless Chromium-based browser (Microsoft Edge or
Google Chrome), so no LaTeX installation is needed.  Relative image paths in
the Markdown are resolved against the Markdown file's folder.
"""
import re
import shutil
import subprocess
import sys
from pathlib import Path

from markdown_it import MarkdownIt
from mdit_py_plugins.anchors import anchors_plugin
from mdit_py_plugins.footnote import footnote_plugin

CSS = """
@page { size: A4; margin: 18mm 16mm 18mm 16mm; }
body { font-family: 'Segoe UI', 'DejaVu Sans', Arial, sans-serif; font-size: 10.2pt; line-height: 1.45; color: #1a1a1a; }
h1 { font-size: 19pt; margin: 0 0 4pt 0; line-height: 1.2; }
h2 { font-size: 13.5pt; border-bottom: 1.5px solid #333; padding-bottom: 2pt; margin-top: 18pt; page-break-after: avoid; }
h3 { font-size: 11.2pt; margin-top: 12pt; page-break-after: avoid; }
p, li { text-align: justify; overflow-wrap: anywhere; }
td, th { overflow-wrap: anywhere; }
table { border-collapse: collapse; margin: 6pt 0 10pt 0; font-size: 8.6pt; width: 100%; page-break-inside: avoid; }
th, td { border: 0.6px solid #999; padding: 2.5pt 4pt; vertical-align: top; }
th { background: #eceae4; text-align: left; }
img { max-width: 100%; display: block; margin: 6pt auto 2pt auto; page-break-inside: avoid; }
figure, .fig { page-break-inside: avoid; }
em.caption, p.caption { font-size: 8.6pt; color: #333; }
code { font-family: Consolas, monospace; font-size: 8.6pt; background: #f4f4f4; padding: 0 2px; }
pre { background: #f4f4f4; padding: 6pt; font-size: 8pt; white-space: pre-wrap; page-break-inside: avoid; }
blockquote { border-left: 3px solid #999; margin-left: 0; padding-left: 8pt; color: #333; }
a { color: #1f4e79; text-decoration: none; }
hr { border: 0; border-top: 1px solid #bbb; }
"""


def find_browser():
    for p in [r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
              r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
              r"C:\Program Files\Google\Chrome\Application\chrome.exe"]:
        if Path(p).exists():
            return p
    for name in ("msedge", "google-chrome", "chromium", "chrome"):
        if shutil.which(name):
            return shutil.which(name)
    raise RuntimeError("No Chromium-based browser found for PDF printing")


def shrink_images(html: str, base: Path, out_dir: Path, max_px: int = 2400) -> str:
    """Replace large raster images by downscaled JPEG copies (keeps the PDF small)."""
    from PIL import Image
    out_dir.mkdir(parents=True, exist_ok=True)

    def repl(m):
        src = m.group(1)
        f = (base / src).resolve()
        if not f.exists() or f.suffix.lower() != ".png":
            return m.group(0)
        dst = out_dir / (f.stem + ".jpg")
        im = Image.open(f).convert("RGB")
        im.thumbnail((max_px, max_px), Image.LANCZOS)
        im.save(dst, "JPEG", quality=88, optimize=True)
        return m.group(0).replace(src, dst.as_uri())

    return re.sub(r'<img src="([^"]+)"', repl, html)


def main(md_path: str, pdf_path: str):
    md_file = Path(md_path).resolve()
    pdf_file = Path(pdf_path).resolve()
    md = MarkdownIt("commonmark", {"html": True, "typographer": True}).enable("table") \
        .use(anchors_plugin, max_level=3, slug_func=lambda s: s.lower().replace(" ", "-").replace(".", "").replace(":", "")) \
        .use(footnote_plugin)
    body = md.render(md_file.read_text(encoding="utf-8"))
    body = shrink_images(body, md_file.parent, Path(pdf_path).resolve().parent / "_img")
    img_uri = (pdf_file.parent / "_img").as_uri() + "/"

    def page(b, base=""):
        return f"<!DOCTYPE html><html><head><meta charset='utf-8'>{base}" \
               f"<style>{CSS}</style><title>{md_file.stem}</title></head><body>{b}</body></html>"

    pdf_file.parent.mkdir(parents=True, exist_ok=True)
    # Web copy: relative image paths, so it works from file:// and from http://localhost.
    html_file = pdf_file.with_suffix(".html")
    html_file.write_text(page(body.replace(img_uri, "_img/")), encoding="utf-8")
    # Print copy: absolute file:// URLs, used only for headless-browser PDF printing.
    print_file = pdf_file.with_suffix(".print.html")
    print_file.write_text(page(body, f"<base href='{md_file.parent.as_uri()}/'>"), encoding="utf-8")
    subprocess.run([find_browser(), "--headless", "--disable-gpu", "--no-pdf-header-footer",
                    f"--print-to-pdf={pdf_file}", print_file.as_uri()], check=True, timeout=300)
    print_file.unlink()
    print(f"wrote {pdf_file} ({pdf_file.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main(*sys.argv[1:3])
