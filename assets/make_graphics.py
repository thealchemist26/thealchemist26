"""Draws the graphics on the profile page. Run: python make_graphics.py file.imzML

The banner and the MSIView graphic show a real fingermark, measured by MALDI at
25 um per pixel. The measurement is not in this repository. Without a file, only
the other graphics are drawn. The MSMatchView spectrum is simulated, from that
software's example. Needs numpy, fonttools, pyimzml and the Inter font (text is
saved as outlines).
"""
import sys
from pathlib import Path
import numpy as np
from fontTools.ttLib import TTFont
from fontTools.pens.svgPathPen import SVGPathPen
from fontTools.pens.transformPen import TransformPen

OUT = Path(__file__).resolve().parent
FONTS = Path("/usr/share/fonts/opentype/inter")
_cache = {}


def font(weight):
    if weight not in _cache:
        f = TTFont(FONTS / f"Inter-{weight}.otf")
        _cache[weight] = f, f.getGlyphSet(), f.getBestCmap(), f["head"].unitsPerEm
    return _cache[weight]


def width(s, size, weight):
    f, _, cmap, upm = font(weight)
    return sum(f["hmtx"][cmap[ord(c)]][0] for c in s) * size / upm


def text(x, y, s, size, fill, weight="Regular", anchor="start", extra=""):
    f, glyphs, cmap, upm = font(weight)
    k = size / upm
    x -= {"start": 0, "middle": .5, "end": 1}[anchor] * width(s, size, weight)
    pen = SVGPathPen(glyphs, ntos=lambda v: f"{v:.1f}".rstrip("0").rstrip("."))
    for c in s:
        g = cmap[ord(c)]
        glyphs[g].draw(TransformPen(pen, (k, 0, 0, -k, x, y)))
        x += f["hmtx"][g][0] * k
    return f'<path fill="{fill}" d="{pen.getCommands()}" {extra}/>'


VIRIDIS = ["#440154", "#482878", "#3e4a89", "#31688e", "#26828e", "#1f9e89", "#35b779", "#6ece58", "#b5de2b", "#fde725"]
MAGMA = ["#0b0724", "#231151", "#4a1079", "#721f81", "#9e2f7f", "#cd4071", "#f1605d", "#fd9668", "#feca8d", "#fcfdbf"]


def ramp(stops, n=20):
    rgb = np.array([[int(c[i:i + 2], 16) for i in (1, 3, 5)] for c in stops])
    t = np.linspace(0, len(stops) - 1, n)
    return ["#%02x%02x%02x" % tuple(int(round(np.interp(v, range(len(stops)), rgb[:, j]))) for j in range(3)) for v in t]


RIDGES, RIDGES_2, OTHER_ION = 283.261, 311.2925, 265.9599


def measure(path, crop=72, skip=1):
    """Ion images (0 to 1, brightest 1% clipped) and the average spectrum as sticks.

    The images are cropped to a square that leaves out the bright first column
    and the unmeasured pixels on the right.
    """
    from pyimzml.ImzMLParser import ImzMLParser
    data = ImzMLParser(str(path))
    ions = (RIDGES, RIDGES_2, OTHER_ION)
    images = np.zeros((len(ions), crop, crop))
    bins = np.zeros(9000)  # 0.1 Da bins
    for i, (x, y, *_) in enumerate(data.coordinates):
        mz, inten = data.getspectrum(i)
        np.add.at(bins, np.minimum((mz * 10).astype(int), 8999), inten)
        if skip < x <= skip + crop and y <= crop:
            for k, ion in enumerate(ions):
                images[k, y - 1, x - 1 - skip] = inten[abs(mz - ion) < .02].sum()
    images = [np.clip(im / np.percentile(im, 99), 0, 1) for im in images]
    peaks = []
    for start in range(1500, 8900, 100):  # The tallest bin in every 10 Da.
        k = start + int(bins[start:start + 100].argmax())
        peaks.append((k / 10 + .05, bins[k]))
    return images, peaks, [(m, bins[int(m * 10)]) for m in (RIDGES, RIDGES_2)]


def pixels(img, x, y, side, stops):
    """Draw an image as one path per colour, joining neighbours in a row."""
    n = img.shape[0]
    cols = ramp(stops)
    q = np.round(img * (len(cols) - 1)).astype(int)
    paths = {}
    for r in range(n):
        c = 0
        while c < n:
            e = c
            while e < n and q[r, e] == q[r, c]:
                e += 1
            if q[r, c]:
                paths.setdefault(q[r, c], []).append(f"M{c} {r}h{e - c}v1h-{e - c}z")
            c = e
    body = "".join(f'<path fill="{cols[k]}" d="{"".join(v)}"/>' for k, v in sorted(paths.items()))
    return (f'<g transform="translate({x} {y}) scale({side / n:.5f})" shape-rendering="crispEdges">'
            f'<rect width="{n}" height="{n}" fill="{cols[0]}"/>{body}</g>')


def svg(name, w, h, title, body, css=""):
    (OUT / name).write_text(
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" role="img">'
        f"<title>{title}</title><style>{css}"
        "@media (prefers-reduced-motion:reduce){*{animation:none!important}}</style>"
        f"{body}</svg>\n")
    print(name, (OUT / name).stat().st_size // 1024, "KB")


BG, LINE, INK, SOFT, GOLD, TEAL = "#0d1b33", "#2b3d5e", "#ffffff", "#b4c2d9", "#ffb020", "#35d0a5"


def panel(w, h):
    return f'<rect x="1" y="1" width="{w - 2}" height="{h - 2}" rx="20" fill="{BG}" stroke="{LINE}" stroke-width="2"/>'


# Protonated ions in MSMatchView's simulated example: name, exact m/z, intensity.
IONS = [("Nicotine", 163.1230, 20181), ("Cotinine", 177.1022, 23670), ("Caffeine", 195.0877, 38748),
        ("Lidocaine", 235.1805, 58312), ("Palmitic acid", 257.2475, 38397), ("Oleic acid", 283.2632, 37010),
        ("Stearic acid", 285.2788, 57023), ("DG 34:1", 577.5190, 26170)]
OTHER = [(69.07, 7000), (81.07, 12000), (95.09, 13500), (109.1, 4000), (121.10, 17237), (137.13, 19926),
         (149.02, 17757), (229.21, 17076), (215.2, 15000), (243.2, 14500), (201.1, 11900), (369.35, 15300),
         (391.28, 15890), (411.4, 13000), (427.39, 17714), (451.45, 17940), (465.4, 15000), (479.48, 18659),
         (493.5, 9500), (507.51, 16615), (521.5, 11500), (535.54, 18905), (549.56, 17941), (563.5, 4500)]
GROW = "@keyframes up{from{transform:scaleY(0)}}"


def sticks(peaks, x0, x1, base, height, colour, w, lo=55, hi=600, delay=.004):
    out = ""
    for mz, inten in peaks:
        x = x0 + (mz - lo) / (hi - lo) * (x1 - x0)
        h = inten / 58312 * height
        out += (f'<rect x="{x - w / 2:.1f}" y="{base - h:.1f}" width="{w}" height="{h:.1f}" rx="{w / 2}" fill="{colour}" '
                f'style="transform-origin:0 {base}px;animation:up .7s {(mz - lo) * delay:.2f}s ease-out backwards"/>')
    return out


def banner(image, peaks, ridge_peaks):
    w, h, side, n = 1200, 400, 320, len(image)
    ix, iy = w - side - 44, 40
    b = panel(w, h)
    b += text(56, 118, "Mass spectrometry", 64, INK, "Bold") + text(56, 190, "software", 64, INK, "Bold")
    b += text(56, 240, "Free, open-source tools for spectra and images", 28, SOFT)
    b += f'<rect x="56" y="359" width="700" height="2" fill="{LINE}"/>'
    # Average spectrum of the same measurement. Square roots keep small peaks visible.
    top = max(i for _, i in peaks)
    for group, colour in ((peaks, "#5b7bb0"), (ridge_peaks, GOLD)):
        b += sticks([(m, (i / top) ** .5 * 58312) for m, i in group], 56, 756, 359, 86, colour, 4, 140, 900, .003)
    b += pixels(image, ix, iy, side, VIRIDIS)
    # The image appears row by row, as an instrument scans it.
    b += (f'<rect class="cover" x="{ix - 1}" y="{iy - 1}" width="{side + 2}" height="{side + 2}" fill="{BG}"/>'
          f'<rect class="beam" x="{ix}" y="{iy}" width="{side}" height="5" fill="#fff"/>')
    css = (GROW + f"@keyframes scan{{from{{transform:scaleY(1)}}}}@keyframes beam{{from{{transform:none;opacity:1}}"
           f"98%{{opacity:1}}to{{transform:translateY({side}px);opacity:0}}}}"
           f".cover{{transform:scaleY(0);transform-origin:0 {iy + side + 1}px;animation:scan 4s steps({n}) backwards}}"
           f".beam{{opacity:0;animation:beam 4s steps({n}) backwards}}")
    svg("banner.svg", w, h, "Mass spectrometry software: free, open-source tools for spectra and images", b, css)


def msiview(images):
    w, h = 1200, 400
    b = panel(w, h) + text(48, 104, "MSIView", 68, INK, "Bold")
    b += text(48, 162, "See where each ion is", 30, SOFT) + text(48, 202, "in your sample", 30, SOFT)
    b += f'<rect x="48" y="238" width="88" height="6" rx="3" fill="{TEAL}"/>'
    side, y = 214, 52
    xs = [462, 698, 934]
    # The two ions with the same pattern are bracketed as a match.
    for x, im, cmap, lab in zip(xs, images, (VIRIDIS, VIRIDIS, MAGMA),
                                ("m/z 283.26", "m/z 311.29", "m/z 265.96")):
        b += pixels(im, x, y, side, cmap) + text(x + side / 2, y + side + 34, lab, 24, INK, "Medium", "middle")
    a, c, yy = xs[0] + side / 2, xs[1] + side / 2, y + side + 50
    b += f'<path d="M{a} {yy}v14H{c}v-14" fill="none" stroke="{TEAL}" stroke-width="3" stroke-linejoin="round"/>'
    b += text((a + c) / 2, yy + 42, "same pattern", 24, TEAL, "SemiBold", "middle")
    b += text(xs[2] + side / 2, yy + 42, "different pattern", 24, "#fd9668", "SemiBold", "middle")
    svg("msiview.svg", w, h, "MSIView: see where each ion is in your sample", b)


def msmatchview():
    w, h = 1200, 400
    b = panel(w, h) + text(48, 104, "MSMatchView", 50, INK, "Bold")
    b += text(48, 162, "Match your peaks", 30, SOFT) + text(48, 202, "to compounds", 30, SOFT)
    b += f'<rect x="48" y="238" width="88" height="6" rx="3" fill="{GOLD}"/>'
    x0, x1, base, top = 440, 1150, 330, 215
    lo, hi = 130, 310
    b += f'<rect x="{x0}" y="{base}" width="{x1 - x0}" height="2" fill="{LINE}"/>'
    for t in range(150, 301, 50):
        x = x0 + (t - lo) / (hi - lo) * (x1 - x0)
        b += text(x, base + 34, str(t), 22, SOFT, "Regular", "middle")
    b += text(x0, base + 34, "m/z", 22, SOFT)
    b += sticks([p for p in OTHER if lo < p[0] < hi], x0, x1, base, top, "#5b7bb0", 5, lo, hi, .006)
    shown = {"Caffeine": 0, "Lidocaine": 0, "Palmitic acid": 0, "Stearic acid": 0, "Nicotine": 0}
    hits = [i for i in IONS if lo < i[1] < hi]
    b += sticks([i[1:] for i in hits], x0, x1, base, top, GOLD, 6, lo, hi, .006)
    for name, mz, inten in hits:
        if name not in shown:
            continue
        x = x0 + (mz - lo) / (hi - lo) * (x1 - x0)
        y = base - inten / 58312 * top - 16
        half = width(name, 22, "SemiBold") / 2 + 14
        cx = min(x, x1 + 14 - half) + (6 if name == "Palmitic acid" else 0)
        b += (f'<g><rect x="{cx - half:.1f}" y="{y - 34:.1f}" width="{2 * half:.1f}" height="36" rx="18" fill="{GOLD}"/>'
              + text(cx, y - 8, name, 22, BG, "SemiBold", "middle") + "</g>")
    svg("msmatchview.svg", w, h, "MSMatchView: match your peaks to compounds", b,
        "*{animation:none!important}")


def button(name, label, fill):
    w = width(label, 17, "SemiBold") + 66
    b = f'<rect width="{w:.0f}" height="42" rx="10" fill="{fill}"/>'
    b += f'<path d="M25 12v13m-6-5 6 6 6-6M17 31h16" fill="none" stroke="{BG}" stroke-width="2.6" stroke-linecap="round" stroke-linejoin="round"/>'
    svg(name, round(w), 42, label, b + text(46, 27, label, 17, BG, "SemiBold"))


if __name__ == "__main__":
    if len(sys.argv) > 1:
        ion_images, spectrum, ridge = measure(sys.argv[1])
        banner(ion_images[0], spectrum, ridge)
        msiview(ion_images)
    msmatchview()
    button("download-msiview.svg", "Download MSIView for Windows", TEAL)
    button("download-msmatchview.svg", "Download MSMatchView for Windows", GOLD)
