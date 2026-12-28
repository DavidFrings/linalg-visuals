"""Create an A4 exercise PDF with grid space for handwriting.

Usage: python3 worksheet.py tasks.json out.pdf
Requires: pip install matplotlib
tasks.json: {"title": str, "subtitle": str, "start": int (first task number, optional), "tasks": [{"text": str, "math": [str, ...]}]}
Optional labels: "task_label" (default "Task {n}") and "page_label" (default "Page {i} of {total}").
Each task gets its own page. A "math" line is a mathtext string or a list of parts;
a part is a mathtext string or a matrix given as a list of rows, e.g. [["1"], ["2"]].
"""
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.collections import LineCollection

plt.rcParams["mathtext.fontset"] = "cm"
W, H, M, CELL = 210, 297, 15, 5  # page size, margin and grid cell in mm


def draw_line(fig, ax, line, y, size=20, row_h=9):
    """Draw one centered formula line and return its height in mm."""
    parts = line if isinstance(line, list) else [line]
    renderer = fig.canvas.get_renderer()

    def width(text):
        t = ax.text(0, 0, text, fontsize=size)
        w = t.get_window_extent(renderer).width / fig.dpi * 25.4
        t.remove()
        return w

    items, gap = [], 2.5
    for p in parts:
        if isinstance(p, str):
            items.append((p, width(p), None))
        else:
            cols = [max(width(f"${row[c]}$") for row in p) for c in range(len(p[0]))]
            items.append((p, sum(cols) + 5 * (len(cols) - 1) + 6, cols))
    height = max([12] + [len(p) * row_h for p, _, cols in items if cols])
    x = W / 2 - (sum(w for _, w, _ in items) + gap * (len(items) - 1)) / 2
    mid = y - height / 2
    for p, w, cols in items:
        if cols is None:
            ax.text(x, mid, p, fontsize=size, va="center")
        else:
            half = len(p) * row_h / 2
            for x0, d in ((x, 1.5), (x + w, -1.5)):  # square brackets
                ax.plot([x0 + d, x0, x0, x0 + d], [mid + half, mid + half, mid - half, mid - half], color="black", lw=1.2)
            cx = x + 3
            for c, cw in enumerate(cols):
                for r, row in enumerate(p):
                    ax.text(cx + cw / 2, mid + half - (r + 0.5) * row_h, f"${row[c]}$", fontsize=size, ha="center", va="center")
                cx += cw + 5
        x += w + gap
    return height


def page(pdf, data, i, task):
    fig = plt.figure(figsize=(W / 25.4, H / 25.4))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.axis("off")
    ax.text(M, H - 14, data["title"], fontsize=10, color="#555555")
    ax.text(W - M, H - 14, data.get("page_label", "Page {i} of {total}").format(i=i, total=len(data["tasks"])), fontsize=10, color="#555555", ha="right")
    ax.plot([M, W - M], [H - 17, H - 17], color="#999999", lw=0.6)
    y = H - 28
    if i == 1 and data.get("subtitle"):
        ax.text(M, y, data["subtitle"], fontsize=10, color="#333333", va="top", linespacing=1.5)
        y -= 6 * (data["subtitle"].count("\n") + 1) + 6
    ax.text(M, y, data.get("task_label", "Task {n}").format(n=data.get("start", 1) + i - 1), fontsize=15, weight="bold", va="top")
    y -= 10
    ax.text(M, y, task["text"], fontsize=12, va="top", linespacing=1.5)
    y -= 7 * (task["text"].count("\n") + 1) + 5
    for line in task["math"]:
        y -= draw_line(fig, ax, line, y) + 5
    # Snap the grid to full cells between the task and the bottom margin
    rows = int((y - M) // CELL)
    top, right = M + rows * CELL, W - M
    lines = [[(M, M + r * CELL), (right, M + r * CELL)] for r in range(rows + 1)]
    lines += [[(x, M), (x, top)] for x in range(M, right + 1, CELL)]
    ax.add_collection(LineCollection(lines, colors="#cfd8e3", linewidths=0.4))
    pdf.savefig(fig)
    plt.close(fig)


def main():
    with open(sys.argv[1], encoding="utf-8") as f:
        data = json.load(f)
    with PdfPages(sys.argv[2]) as pdf:
        for i, task in enumerate(data["tasks"], 1):
            page(pdf, data, i, task)


if __name__ == "__main__":
    main()
