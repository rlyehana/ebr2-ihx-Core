"""ANL/NSE-22/11 Rev.2의 벡터 그림만 입력으로 사용한다. 원자료 취득기가 아니다."""

import argparse
import bisect
from pathlib import Path

import pdfplumber

from ports import ROOT, save

OUT = ROOT / "review" / "pumps"
COLORS = {
    (0.8, 0.0, 0.0): "hp2",
    (0.0, 0.0, 0.8): "lp2",
    (0.757, 0.306, 0.306): "hot",
    (0.698, 0.4, 0.698): "in_hp",
    (0.4, 0.698, 0.698): "in_lp",
}


def curves(page, low, high):
    # 그래프 전체 프레임과 내부 좌표 사각형 중 후자를 사용한다.
    rec = [
        a for a in page.rects + page.curves if a["width"] > 270 and a["height"] > 175
    ][1]
    x0, x1, top, bottom = [rec[k] for k in ("x0", "x1", "top", "bottom")]
    series = {}
    for line in page.curves:
        rgb = line["stroking_color"]
        if not (
            line["stroke"]
            and line["dash"]
            and line["linewidth"] == 3
            and isinstance(rgb, tuple)
        ):
            continue
        name = COLORS.get(tuple(round(i, 3) for i in rgb))
        if name is None or line["top"] > bottom + 1 or line["width"] < 0.1:
            continue
        pts = series.setdefault(name, [])
        for x, y in line["pts"]:
            if top - 0.01 <= y <= bottom + 0.01 and x0 - 0.02 <= x <= x1 + 0.02:
                t = (x - x0) * 900 / (x1 - x0)
                if not pts or t > pts[-1][0] + 1e-6:
                    pts.append((t, low + (bottom - y) * (high - low) / (bottom - top)))
    for name, pts in series.items():
        if len(pts) < 400 or pts[-1][0] < 896:
            raise ValueError((page.page_number, name, len(pts)))
    return series


def sample(pts, t):
    j = bisect.bisect_left(pts, (t,))
    if j == 0:
        return pts[0][1] if pts[0][0] - t < 0.1 else None
    if j == len(pts):
        return pts[-1][1] if t - pts[-1][0] < 0.1 else None
    x, u = pts[j - 1]
    y, v = pts[j]
    if y - x > 20:
        return None
    return u + (v - u) * (t - x) / (y - x)


def main(path):
    with pdfplumber.open(path) as pdf:
        if len(pdf.pages) != 225:
            raise ValueError("ANL/NSE-22/11 Rev.2, 225 pages required")
        for case, p, q, r, zoom_top, Tmax in [
            ("SHRT17", 155, 157, 158, 10, 800),
            ("SHRT45R", 170, 171, 172, 24, 850),
        ]:
            full = curves(pdf.pages[p - 1], 0, 220)
            zoom = curves(pdf.pages[q - 1], 0, zoom_top)
            thermal = curves(pdf.pages[r - 1], 600, Tmax)
            keys = ["hp2", "lp2", "in_hp", "in_lp", "hot"]
            series = {**full, **thermal}
            rows = []
            for t in range(901):
                v = [sample(series[k], t) for k in keys]
                if case == "SHRT45R" and 70 <= t <= 200:
                    v[-1] = None
                rows.append([t] + [round(y, 6) if y is not None else None for y in v])
            for k in keys[:2]:
                diffs = [
                    abs(sample(full[k], t) - sample(zoom[k], t))
                    for t in range(120, 901)
                    if sample(full[k], t) is not None and sample(zoom[k], t) is not None
                ]
                print(case, k, len(diffs), max(diffs), sum(diffs) / len(diffs))
                assert len(diffs) > 770 and max(diffs) < 0.1
            columns = [
                "time_s",
                "hp2_kg_s",
                "lp2_kg_s",
                "in_hp_K",
                "in_lp_K",
                "outlet_backup_K" if case == "SHRT17" else "zpipe_in_K",
            ]
            print(
                case,
                [sum(v[j] is None for v in rows) for j in range(6)],
                rows[0],
                rows[-1],
            )
            save(OUT / f"{case}_figures.csv", [dict(zip(columns, row)) for row in rows])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("pdf", type=Path)
    main(ap.parse_args().pdf)
