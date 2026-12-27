# Replaces text labels in raster figure panels (OCR boxes, same font and baseline). Set M and S below to the unpacked document media folders.
"""Text surgery on raster figures: find an old label with OCR, erase it, and draw the new label in Liberation Serif
(metric twin of Times New Roman, the font of the original matplotlib figures) at the same size and baseline."""
import re, difflib
import numpy as np
import pytesseract
from PIL import Image, ImageDraw, ImageFont

FONTS = {"regular": "/usr/share/fonts/truetype/liberation/LiberationSerif-Regular.ttf",
         "bold": "/usr/share/fonts/truetype/liberation/LiberationSerif-Bold.ttf",
         "italic": "/usr/share/fonts/truetype/liberation/LiberationSerif-Italic.ttf"}
LOG = []


def ocr_words(im, box=None, psm=11):
    crop = im.crop(box) if box else im
    ox, oy = (box[0], box[1]) if box else (0, 0)
    d = pytesseract.image_to_data(crop.convert("L"), config=f"--psm {psm}", output_type=pytesseract.Output.DICT)
    out = []
    for i, w in enumerate(d["text"]):
        if w.strip():
            out.append(dict(text=w, x0=d["left"][i] + ox, y0=d["top"][i] + oy, x1=d["left"][i] + d["width"][i] + ox, y1=d["top"][i] + d["height"][i] + oy,
                            line=(d["block_num"][i], d["par_num"][i], d["line_num"][i])))
    return out


def _norm(s):
    return re.sub(r"[^a-z0-9]", "", s.lower())


def find_phrase(im, phrase, box=None, psm=11, min_ratio=0.75):
    """bbox of the word sequence best matching `phrase` (words on one text line, left to right)"""
    words = ocr_words(im, box, psm)
    target = _norm(phrase); best = (0, None)
    for i in range(len(words)):
        acc = ""; x0 = y0 = 1e9; x1 = y1 = -1
        for j in range(i, min(i + 12, len(words))):
            w = words[j]
            if j > i and (abs(w["y0"] - words[i]["y0"]) > 0.8 * (words[i]["y1"] - words[i]["y0"]) or w["x0"] < x1 - 5):
                break
            acc += _norm(w["text"]); x0, y0, x1, y1 = min(x0, w["x0"]), min(y0, w["y0"]), max(x1, w["x1"]), max(y1, w["y1"])
            r = difflib.SequenceMatcher(None, acc, target).ratio()
            if r > best[0]:
                best = (r, (x0, y0, x1, y1))
    if best[0] < min_ratio:
        raise ValueError(f"phrase not found: {phrase!r} (best ratio {best[0]:.2f}); words: {[w['text'] for w in words][:40]}")
    return best[1]


def ink_bbox(im, box, bg=None, thr=60):
    a = np.asarray(im.convert("RGB").crop(box)).astype(int)
    if bg is None:
        bg = np.median(np.concatenate([a[0], a[-1], a[:, 0], a[:, -1]]), axis=0)
    diff = np.abs(a - np.array(bg)).sum(axis=2) > thr
    ys, xs = np.where(diff)
    if len(xs) == 0:
        raise ValueError("no ink in box")
    return (box[0] + xs.min(), box[1] + ys.min(), box[0] + xs.max() + 1, box[1] + ys.max() + 1), tuple(int(v) for v in bg)


def text_ink(text, font):
    im = Image.new("L", (int(font.size * (len(text) + 4)), int(font.size * 3)), 0)
    ImageDraw.Draw(im).text((font.size, font.size), text, font=font, fill=255)
    ys, xs = np.where(np.asarray(im) > 60)
    return xs.min() - font.size, ys.min() - font.size, xs.max() + 1 - font.size, ys.max() + 1 - font.size   # relative to the draw origin


def fit_font(old_text, width, style):
    lo, hi = 8, 400
    while hi - lo > 1:
        mid = (lo + hi) // 2
        x0, _, x1, _ = text_ink(old_text, ImageFont.truetype(FONTS[style], mid))
        lo, hi = (mid, hi) if x1 - x0 <= width else (lo, mid)
    return ImageFont.truetype(FONTS[style], lo)


def replace(im, old_text, new_text, box=None, align="left", style="regular", color=(0, 0, 0), phrase=None, pad=4, size_from=None, erase_extra=(0, 0, 0, 0),
            psm=11, exact_box=None):
    """Replace the label `old_text` (found by OCR inside `box`, or given as `exact_box`) by `new_text`.
    The font size is fitted so that `old_text` has the measured ink width; the new text keeps the old baseline."""
    if exact_box is None:
        ob = find_phrase(im, phrase or old_text, box, psm)
        search = (ob[0] - 6, ob[1] - 6, ob[2] + 6, ob[3] + 6)
    else:
        search = exact_box
    (ix0, iy0, ix1, iy1), bg = ink_bbox(im, search)
    font = fit_font(size_from or old_text, ix1 - ix0, style)
    ox0, oy0, ox1, oy1 = text_ink(size_from or old_text, font)
    if color is None:
        a = np.asarray(im.convert("RGB").crop((ix0, iy0, ix1, iy1))).reshape(-1, 3).astype(int)
        dist = np.abs(a - np.array(bg)).sum(axis=1)
        color = tuple(int(v) for v in np.median(a[dist >= np.percentile(dist, 85)], axis=0))
    d = ImageDraw.Draw(im)
    e = erase_extra
    d.rectangle([ix0 - pad - e[0], iy0 - pad - e[1], ix1 + pad + e[2], iy1 + pad + e[3]], fill=bg)
    nx0, ny0, nx1, ny1 = text_ink(new_text, font)
    base_x = {"left": ix0 - nx0, "right": ix1 - nx1, "center": (ix0 + ix1) / 2 - (nx0 + nx1) / 2}[align]
    base_y = iy0 - oy0                      # same origin (baseline) as the old text
    d.text((base_x, base_y), new_text, font=font, fill=color)
    LOG.append((old_text, new_text, font.size, (ix0, iy0, ix1, iy1)))
    return (base_x + nx0, base_y + ny0, base_x + nx1, base_y + ny1)
