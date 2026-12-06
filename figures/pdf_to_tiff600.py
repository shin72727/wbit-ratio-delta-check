"""Render vector figure PDFs to 600-dpi RGB TIFF (LZW) with PyMuPDF (Figure 2 and Figure 3 TIFFs), or,
with --png, to a 300-dpi PNG (Figure 2 PNG).

Usage: python pdf_to_tiff600.py [--png] [name ...]     (default: "Figure 3")
Reads and writes in FIG (set below).
"""
import sys
from pathlib import Path

import fitz  # PyMuPDF
from PIL import Image

FIG = Path(r"<local figure folder>")  # local folder outside this repository; set before running
args = sys.argv[1:]
png = "--png" in args
names = [a for a in args if a != "--png"] or ["Figure 3"]
for name in names:
    pdf = FIG / f"{name}.pdf"
    page = fitz.open(pdf)[0]
    if png:
        out = FIG / f"{name}.png"
        page.get_pixmap(dpi=300).save(out)
        print(f"{out.name}: 300 dpi PNG, page {page.rect.width:.0f}x{page.rect.height:.0f} pt")
        continue
    pix = page.get_pixmap(dpi=600, alpha=False)
    im = Image.frombytes("RGB", (pix.width, pix.height), pix.samples)
    out = FIG / f"{name}.tif"
    im.save(out, compression="tiff_lzw", dpi=(600, 600))
    chk = Image.open(out)
    print(f"{out.name}: {chk.size[0]}x{chk.size[1]} px, {chk.info.get('dpi')} dpi, {chk.mode}, "
          f"{chk.info.get('compression')}, page {page.rect.width:.0f}x{page.rect.height:.0f} pt")
