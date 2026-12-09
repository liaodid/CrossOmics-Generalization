"""Create Week 2 figures from Tahoe alignment pseudobulk metadata."""
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

ROOT = Path(r"D:\research\杭医所\CrossOmics-Generalization")
PARTS = ROOT / "reports" / "parts_946c2dde4ebaa65b"
OUT = ROOT / "overleaf_week2_assets"
OUT.mkdir(parents=True, exist_ok=True)

BLUE = "#2A78D6"
BLUE_DARK = "#173B66"
ORANGE = "#EB6834"
GRAY = "#626B76"
LIGHT = "#F4F6F9"
INK = "#24292F"


def _font(size, bold=False):
    path = Path(r"C:\Windows\Fonts\arialbd.ttf" if bold else r"C:\Windows\Fonts\arial.ttf")
    return ImageFont.truetype(str(path), size) if path.exists() else ImageFont.load_default()


SMALL = _font(22)
LABEL = _font(26)
TITLE = _font(34, True)
BIG = _font(58, True)


def txt(draw, xy, value, fill=INK, f=LABEL, anchor=None):
    draw.text(xy, str(value), fill=fill, font=f, anchor=anchor)


def save(img, name):
    img.save(OUT / name, format="PNG", optimize=True)


rows = []
for path in sorted(PARTS.glob("*.pb.csv")):
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            row["n_cells"] = int(row["n_cells"])
            row["shard"] = path.name.replace(".pb.csv", "")
            rows.append(row)

sample_cells = defaultdict(int)
sample_rows = Counter()
plate_cells = defaultdict(int)
shard_rows = Counter()
cell_lines = Counter()
for row in rows:
    sample_cells[row["sample"]] += row["n_cells"]
    sample_rows[row["sample"]] += 1
    plate_cells[row["plate"]] += row["n_cells"]
    shard_rows[row["shard"]] += 1
    cell_lines[row["cell_line_id"]] += 1

summary = {
    "source_shards": 3388,
    "candidate_shards": 3312,
    "nonempty_part_stems": len(shard_rows),
    "part_files": len(list(PARTS.glob("*.pb.csv"))),
    "sample_rows_across_parts": len(rows),
    "pseudobulk_rows": len(sample_cells),
    "selected_cells": sum(sample_cells.values()),
    "cell_lines": dict(cell_lines),
    "plates": len(plate_cells),
    "plate_cells": dict(sorted(plate_cells.items())),
    "sample_cells_min": min(sample_cells.values()),
    "sample_cells_median": sorted(sample_cells.values())[len(sample_cells) // 2],
    "sample_cells_max": max(sample_cells.values()),
    "shard_rows_max": max(shard_rows.values()),
}
(OUT / "week2_tahoe_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

# Figure 1: scan funnel.
img = Image.new("RGB", (1800, 1000), "white")
d = ImageDraw.Draw(img)
txt(d, (80, 48), "Tahoe-100M alignment: scan to usable output", BLUE_DARK, TITLE)
stages = [("Source shards", "3,388", BLUE_DARK, 1520), ("Candidate shards", "3,312", BLUE, 1385), ("Non-empty parts", "3,308", ORANGE, 1250), ("Pseudobulk samples", "119", BLUE_DARK, 1115)]
for i, (label, value, color, width) in enumerate(stages):
    y = 170 + i * 175
    x0 = (1800 - width) // 2
    x1 = x0 + width
    d.rounded_rectangle((x0, y, x1, y + 100), radius=18, fill=color)
    txt(d, (x0 + 26, y + 50), label, "white", LABEL, "lm")
    txt(d, (x1 - 26, y + 50), value, "white", BIG, "rm")
txt(d, (900, 895), "Selected cells: 161,217    |    cell line: CVCL_0332    |    plates: 14", GRAY, LABEL, "mm")
save(img, "fig10_tahoe_alignment_funnel.png")

# Figure 2: top samples.
img = Image.new("RGB", (1800, 1100), "white")
d = ImageDraw.Draw(img)
txt(d, (80, 42), "Top samples by selected cells", BLUE_DARK, TITLE)
top = sorted(sample_cells.items(), key=lambda item: item[1], reverse=True)[:15]
max_value = max(value for _, value in top)
left, right, top_y, row_h = 240, 1660, 135, 56
for i, (sample, value) in enumerate(top):
    y = top_y + i * row_h
    txt(d, (left - 24, y + 22), sample.replace("smp_", ""), GRAY, SMALL, "ra")
    d.rounded_rectangle((left, y, right, y + 34), radius=8, fill=LIGHT)
    bar = int((right - left) * value / max_value)
    d.rounded_rectangle((left, y, left + bar, y + 34), radius=8, fill=BLUE)
    txt(d, (min(right - 8, left + bar + 16), y + 17), f"{value:,}", INK, SMALL, "lm")
txt(d, (900, 1015), "Each sample total is summed across all exported parts; n = 119 samples.", GRAY, SMALL, "mm")
save(img, "fig11_tahoe_sample_cells.png")

# Figure 3: plate coverage.
img = Image.new("RGB", (1800, 1050), "white")
d = ImageDraw.Draw(img)
txt(d, (80, 42), "Selected cells by plate", BLUE_DARK, TITLE)
plates = sorted(plate_cells, key=lambda name: int(name.replace("plate", "")))
max_cells = max(plate_cells.values())
base_y, chart_h = 860, 650
left, chart_w = 150, 1500
step = chart_w // len(plates)
bar_w = step - 18
for i, plate in enumerate(plates):
    x = left + i * step + 12
    h = int(chart_h * plate_cells[plate] / max_cells)
    d.rounded_rectangle((x, base_y - h, x + bar_w, base_y), radius=8, fill=ORANGE)
    txt(d, (x + bar_w // 2, base_y + 28), plate.replace("plate", "P"), GRAY, SMALL, "ma")
    txt(d, (x + bar_w // 2, base_y - h - 16), f"{plate_cells[plate]:,}", INK, SMALL, "ms")
txt(d, (900, 980), "All 14 plates are represented; bar heights show selected-cell totals.", GRAY, SMALL, "mm")
save(img, "fig12_tahoe_plate_cells.png")

# Figure 4: shard row distribution.
img = Image.new("RGB", (1800, 1000), "white")
d = ImageDraw.Draw(img)
txt(d, (80, 42), "Samples contributed per exported shard", BLUE_DARK, TITLE)
counts = Counter(shard_rows.values())
xs = list(range(1, max(counts) + 1))
max_count = max(counts.values())
left, base_y, chart_w, chart_h = 180, 800, 1450, 560
step = chart_w // len(xs)
bar_w = step - 16
for i, x_value in enumerate(xs):
    x = left + i * step
    h = int(chart_h * counts.get(x_value, 0) / max_count)
    d.rounded_rectangle((x, base_y - h, x + bar_w, base_y), radius=8, fill=BLUE)
    txt(d, (x + bar_w // 2, base_y + 30), x_value, GRAY, SMALL, "ma")
    txt(d, (x + bar_w // 2, base_y - h - 14), f"{counts.get(x_value, 0):,}", INK, SMALL, "ms")
txt(d, (900, 930), f"{len(shard_rows):,} non-empty shard outputs; at most {max(shard_rows.values())} sample rows per shard.", GRAY, SMALL, "mm")
save(img, "fig13_tahoe_shard_rows.png")

print(json.dumps(summary, ensure_ascii=False, indent=2))
