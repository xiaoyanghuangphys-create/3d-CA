"""Rebuild diagrams and the intervention table from the original raw data."""

import hashlib
import json
import math
import os
import statistics
from pathlib import Path

os.environ["SOURCE_DATE_EPOCH"] = "1798761600"
os.chdir(Path(__file__).resolve().parent)
if not __debug__:
    raise RuntimeError("Run with assertion checking enabled")

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

navy, teal, rust, slate, light, blue, peach = [
    HexColor(c)
    for c in [
        "#132D41",
        "#00665F",
        "#993F25",
        "#476073",
        "#E6F5F0",
        "#E9F0F6",
        "#FBEEE8",
    ]
]


def label(x, y, t, size=9, c=navy, b=False):
    a.setFillColor(c)
    a.setFont("Helvetica-Bold" if b else "Helvetica", size)
    a.drawCentredString(x, y, t)


def arrow(x, x1, y, col):
    a.setStrokeColor(col)
    a.setLineWidth(1.2)
    a.line(x, y, x1, y)
    a.line(x1 - 3.5, y + 3, x1, y)
    a.line(x1 - 3.5, y - 3, x1, y)


a = Canvas("road.pdf", pagesize=(480, 72))
for i, (title, v1, v2) in enumerate(
    [
        ("Assume triviality", "Put the spin map", "on a large torus."),
        ("Fix the blank", "Separate the two", "ends of a strip."),
        ("Count dimensions", "Recover integer", "transfer matrices."),
        ("Contradiction", "Gu rules out the", "rational product."),
    ]
):
    x = i * 124 + 54
    c = [navy, teal, teal, rust][i]
    a.setFillColor([blue, light, light, peach][i])
    a.roundRect(x - 54, 5, 108, 62, 5, fill=1, stroke=0)
    label(x, 49, title, 10, c, True)
    label(x, 31, v1, 9.6, navy)
    label(x, 19, v2, 9.6, navy)
    if i < 3:
        arrow(x + 57, x + 67, 36, slate)
a.showPage()
a.save()
a = Canvas("arm.pdf", pagesize=(480, 77))
a.setStrokeColor(teal)
a.setFillColor(HexColor("#B6E7DB"))
p = a.beginPath()
p.moveTo(45, 33)
for x, y in [
    (144, 33),
    (144, 16),
    (303, 16),
    (303, 33),
    (399, 33),
    (399, 43),
    (303, 43),
    (303, 60),
    (144, 60),
    (144, 43),
    (45, 43),
]:
    p.lineTo(x, y)
p.close()
a.drawPath(p, fill=1)
a.setLineWidth(0.85)
a.setDash(3, 2)
a.setStrokeColor(rust)
a.line(303, 16, 478, 16)
a.line(303, 60, 478, 60)
a.setDash()
for x, t in [(29, "v"), (415, "v'")]:
    a.setFillColor(navy)
    a.roundRect(x - 16, 22, 32, 32, 2, fill=1, stroke=0)
    label(x, 34, t, 13, HexColor("#FFFFFF"), True)
label(76, 61, "Free box", 9.5, navy, True)
a.setStrokeColor(slate)
a.line(51, 63, 38, 53)
label(223, 35, "Physical arm", 10, teal, True)
label(223, 65, "Upper face", 9.5, slate)
label(223, 4, "Lower face", 9.5, slate)
label(391, 65, "Ray from v continues", 9.5, rust, True)
arrow(435, 470, 38, rust)
label(393, 4, "Neighborhood of the second hole", 9, slate)
a.showPage()
a.save()

base = Path("../..")
for entry in (base / "artifacts.sha256").read_text().splitlines():
    digest, name = entry.split()
    if name.startswith("results/"):
        assert hashlib.sha256((base / name).read_bytes()).hexdigest() == digest, name
data = base / "results"
# Figure 1. Schematic registrations. The marks are illustrative, not samples.
a = Canvas("front.pdf", pagesize=(480, 143))


def plane(cx, cy, kind, c, r=1):
    ox, oy = cx - 28 * r, cy - 22 * r
    for i in range(5):
        for j in range(4):
            a.setFillColor([c, light if c == teal else blue][(i * 3 + j * 5) % 7 > 3])
            a.roundRect(
                ox + (i * 10 + j * 2) * r,
                oy + j * 10 * r,
                9 * r,
                9 * r,
                1,
                fill=1,
                stroke=0,
            )
    if kind == "X":
        a.setStrokeColor(rust)
        a.setLineWidth(1.5)
        for i, j in [(0, 1), (1, 2), (2, 1), (3, 0)]:
            x, y = ox + (i * 10 + j * 2 + 4.5) * r, oy + (j * 10 + 4.5) * r
            a.line(x, y, x + 10 * r, y)
            a.line(x, y, x + 2 * r, y + 10 * r)
    label(cx, cy - 22 * r - 10, kind, 9, navy, True)


for off, name, detail, col in [
    (0, "One incoming sheet", "Required reach grows with width", rust),
    (245, "Two independent sheets", "A joint radius-two code suffices", teal),
]:
    a.setFillColor(HexColor("#F2F6F7"))
    a.roundRect(off + 1, 3, 233, 137, 6, stroke=0, fill=1)
    label(off + 117, 121, name, 11, navy, True)
    label(off + 117, 14, detail, 9.8, col, True)
plane(43, 77, "X", navy)
plane(191, 77, "U", teal)
arrow(78, 157, 75, rust)
label(117, 83, "single wall", 9, rust, True)
label(117, 60, "L by L torus", 8, slate)
for y in [96, 54]:
    plane(288, y, "X", navy, 0.62)
    plane(437, y, "U", teal, 0.62)
a.setLineWidth(1)
a.setStrokeColor(teal)
for y in [96, 54]:
    a.line(310, y, 339, 75)
    a.line(380, 75, 401, y)
    arrow(401, 413, y, teal)
a.setFillColor(teal)
a.roundRect(335, 62, 51, 26, 5, fill=1, stroke=0)
label(360.5, 72, "joint wall", 9, HexColor("#ffffff"), True)
a.showPage()
a.save()


def positions(masks, L):
    bits = 0
    for x in masks:
        bits |= int(x, 16)
    assert bits.bit_length() <= L * L
    while bits:
        v = bits & -bits
        yield divmod(v.bit_length() - 1, L)
        bits -= v


def dist(u, v, L):
    return max(min(abs(i - j), L - abs(i - j)) for i, j in zip(u, v))


slab = json.loads((data / "slab.json").read_text())
names = ["rank", "reorder", "joint", "identity", "shift"]
titles = ["Rank", "Reordered", "Joint", "Identity", "Half-shift"]
assert [x["wall"] for x in slab] == names
a = Canvas("pulse.pdf", pagesize=(480, 116))
for i, shot in enumerate(slab):
    assert shot["reversed"]
    frame = shot["history"][4]
    assert (frame["t"], frame["height"], frame["channel"]) == (4, 0, "r")
    locs = set(positions(frame["masks"], 16))
    assert len(locs) == frame["changed"]
    src = tuple(shot["source_site"])
    reach = max(dist(v, src, 16) for v in locs)
    assert reach == frame["reach"]
    x = i * 97 + 46
    label(x, 106, titles[i], 10, navy, True)
    for col in range(16):
        for row in range(16):
            a.setFillColor(
                [rust, rust, teal, navy, navy][i]
                if (col, row) in locs
                else HexColor("#DFE8EC")
            )
            a.rect(x - 40 + col * 5, 20 + row * 5, 4.55, 4.55, stroke=0, fill=1)
    a.setLineWidth(1.25)
    a.setStrokeColor(HexColor("#D98900"))
    a.circle(x - 40 + src[0] * 5 + 2.25, 20 + src[1] * 5 + 2.25, 3.5, stroke=1, fill=0)
    label(
        x,
        5,
        f"Reach {reach}   /   {len(locs)} {'site' if len(locs) == 1 else 'sites'}",
        8.6,
        navy,
    )
a.showPage()
a.save()

rows = [json.loads(x) for x in (data / "cases.jsonl").read_text().splitlines()]
assert len(rows) == 1260
assert sum(r["mode"] == "paired" for r in rows) == 100
assert sum(r["mode"] == "random" for r in rows) == 860
for row in rows:
    L = row["L"]
    edited = set(positions(row["sources"], L))
    dst = set(positions(row["outputs"], L))
    anchor = tuple(row["anchor"])
    assert dst and edited and row["changed"] == len(dst)
    if row["mode"] == "paired":
        reach = min(dist(u, anchor, L) for u in edited) if anchor in dst else None
    else:
        assert edited == {anchor}
        reach = max(dist(u, anchor, L) for u in dst)
    assert reach == row["radius"]

width = [4, 8, 16, 32, 64]
directions = ["forward", "inverse"]


def sample(L, name, di):
    return [
        r
        for r in rows
        if r["L"] == L
        and r["wall"] == name
        and r["direction"] == di
        and r["mode"] == "random"
    ]


def score(L, name, op):
    return " / ".join(format(op(sample(L, name, di)), "g") for di in directions)


def totals(name):
    return [sum(row["changed"] for row in sample(64, name, d)) for d in directions]


assert totals("rank") == [629, 13247]
assert totals("joint") == [36, 33]
# The table includes the three constrained converters. The two ordinary
# controls are also checked at every width, in both directions.
rand = [r for r in rows if r["mode"] == "random"]
assert sum(r["wall"] in names[:3] for r in rand) == 516
assert sum(r["wall"] in names[3:] for r in rand) == 344
radii = {}
with open("trials.tex", "w") as fo:
    for L, n in zip(width, [24, 24, 20, 12, 6]):
        hi = dict(zip(names, [L // 2, L // 2, 2, 0, L // 2]))
        cells = [str(L), str(n)]
        for name in names:
            for di in directions:
                q = sample(L, name, di)
                assert len(q) == n
                radii[name, L, di] = max(r["radius"] for r in q)
                assert radii[name, L, di] == hi[name]
                if name in names[3:]:
                    assert all(r["radius"] == hi[name] and r["changed"] == 1 for r in q)
            if name in names[:3]:
                cells.append(
                    score(
                        L,
                        name,
                        lambda q, target=hi[name]: sum(
                            r["radius"] == target for r in q
                        ),
                    )
                )
        for name in ["rank", "joint"]:
            cells.append(
                score(L, name, lambda q: statistics.median(r["changed"] for r in q))
            )
        fo.write(" & ".join(cells) + r" \\" + "\n")
print("Checked 1,260 masks, paired nulls, random maxima and table denominators.")

a = Canvas("bounds.pdf", pagesize=(480, 166))


def dot(x, y, col, s=3):
    a.setFillColor(col)
    a.circle(x, y, s, fill=1, stroke=0)


for side in (0, 1):
    of = side * 244
    label(
        of + 119,
        154,
        ["Optimum radius in sites", "Measured radius in sites"][side],
        11,
        navy,
        True,
    )

    def xx(i, offset=of):
        return offset + 24 + i * 48

    def yy(y):
        return 33 + y * 3.25

    a.setLineWidth(0.6)
    for y in [0, 8, 16, 24, 32]:
        a.setStrokeColor(HexColor("#CFDCE3"))
        a.line(xx(0) - 4, yy(y), xx(4) + 5, yy(y))
        label(of + 8, yy(y) - 3, str(y), 8.5, slate)
    for i, L in enumerate(width):
        label(xx(i), 19, str(L), 8.6, navy)
        if side == 0:
            y = yy(math.ceil((L - 2) / 4))
            y2 = yy(L // 2)
            a.setStrokeColor(rust)
            a.setLineWidth(2.7)
            a.line(xx(i) - 3, y, xx(i) - 3, y2)
            dot(xx(i) - 3, y, rust, 2.6)
            dot(xx(i) - 3, y2, rust, 2.6)
            dot(xx(i) + 3, yy(2), teal)
        else:
            dot(xx(i) - 3, yy(radii["rank", L, "forward"]), rust)
            dot(xx(i) + 3, yy(radii["joint", L, "forward"]), teal)
            dot(xx(i), yy(radii["identity", L, "forward"]), navy, 2.6)
    label(of + 115, 4, "Transverse width L", 8.8, slate)
    if side == 0:
        label(of + 77, 122, "One-copy bounds", 9, rust, True)
        label(of + 76, 108, "Two-copy bound", 9, teal, True)
    else:
        label(of + 95, 122, "Both ranks and half-shift", 9, rust, True)
        label(of + 60, 108, "Joint", 9, teal, True)
        label(of + 107, 108, "Identity", 9, navy, True)
a.showPage()
a.save()

# The interval J and its two independent tests, with the cylinder cut in the exterior.
a = Canvas("strip.pdf", pagesize=(480, 63))
for x0, x1, col, txt in [
    (0, 69, blue, "Fixed"),
    (69, 166, peach, "Left tests"),
    (166, 314, light, "Free interior"),
    (314, 411, peach, "Right tests"),
    (411, 480, blue, "Fixed"),
]:
    a.setFillColor(col)
    a.rect(x0, 17, x1 - x0, 26, stroke=0, fill=1)
    label((x0 + x1) / 2, 27, txt, 9, navy, True)
for x, txt in [(69, "-r"), (411, "W + r")]:
    a.setLineWidth(0.8)
    a.setStrokeColor(navy)
    a.line(x, 14, x, 46)
    label(x, 3, txt, 9, navy)
for x, txt in [(117, "Column 0     /     flag u"), (363, "Column W     /     flag v")]:
    a.setStrokeColor(rust)
    a.setLineWidth(1)
    a.line(x, 43, x, 51)
    label(x, 54, txt, 9, rust, True)
a.showPage()
a.save()
