"""하부 플레넘 유량 및 정지 후 한 개 HP 경로의 압력수지를 그린다."""

from ports import CASES, ROOT, read


def plot():
    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="752" viewBox="0 0 1100 752">',
        "<title>세 조건의 하부 입구 유량과 SHRT-17의 900초 압력수지</title>",
        '<rect width="1100" height="752" fill="#f8fafc" rx="16"/>',
        '<g font-family="Malgun Gothic, Apple SD Gothic Neo, sans-serif" fill="#18344a">',
    ]

    def text(x, y, s, size=16, weight=400, col="#18344a", align="start"):
        out.append(
            f'<text x="{x}" y="{y}" text-anchor="{align}" font-size="{size}" font-weight="{weight}" fill="{col}">{s}</text>'
        )

    def line(x, y, x2, y2, col="#cbd9e4", w=1):
        out.append(f'<path d="M{x} {y} L{x2} {y2}" stroke="{col}" stroke-width="{w}"/>')

    colors = ["#59677c", "#ba461c", "#087477"]
    text(38, 44, "하부 플레넘 입구 유량    H + L", 25, 700)
    for i, (name, col) in enumerate(zip(("정상 기준", "SHRT-17", "SHRT-45R"), colors)):
        x = 594 + 158 * i
        line(x, 37, x + 26, 37, col, 4)
        text(x + 35, 43, name, 17, 600, col)
    flows = [read(ROOT / "results" / case / "01_pumps.csv") for case in CASES]
    for j, (left, ticks, high) in enumerate(
        ((80, [0, 15, 30, 45, 60], 500), (612, [60, 120, 300, 600, 900], 50))
    ):
        x0, x1 = ticks[0], ticks[-1]
        text(
            left,
            90,
            ("초기 60초" if j == 0 else "60초 이후 확대") + "    ·    kg/s",
            17,
            700,
        )

        def xy(t, v, origin=left, start=x0, end=x1, top=high):
            return origin + 420 * (t - start) / (end - start), 344 - v / top * 224

        for y in range(0, high + 1, high // 5):
            _, h = xy(x0, y)
            line(left, h, left + 420, h)
            text(left - 11, h + 5, y, 14, 400, align="end")
        for x in ticks:
            u, h = xy(x, 0)
            text(u, h + 24, x, 14, 400, align="middle")
        text(left + 434, 368, "s", 14)
        for k, (rows, col) in enumerate(zip(flows, colors)):
            if j and k == 0:
                continue
            pts = [
                xy(float(r["time_s"]), float(r["mdot_kg_s"]))
                for r in rows
                if x0 <= float(r["time_s"]) <= x1
            ]
            points = " ".join(f"{x:.2f},{v:.2f}" for x, v in pts)
            out.append(
                f'<polyline points="{points}" stroke="{col}" stroke-linejoin="round" stroke-width="3.1" fill="none"/>'
            )
            if j:
                x, y = pts[-1]
                out.append(f'<circle cx="{x}" cy="{y}" r="4.5" fill="{col}"/>')
                text(
                    x - 4,
                    y - 13,
                    f"{float(rows[-1]['mdot_kg_s']):.3f}",
                    16,
                    700,
                    col,
                    "end",
                )
    text(
        80,
        407,
        "정상 기준은 464.94 kg/s로 일정해 오른쪽 확대도에서 생략했다. 두 시험의 출력과 운전 조건은 서로 다르다.",
        16,
        400,
        "#526780",
    )
    line(40, 435, 1060, 435)
    text(
        38,
        481,
        "SHRT-17    ·    900초    ·    1번 펌프에서 고압관을 거쳐 풀로 돌아오는 한 경로",
        21,
        700,
    )
    data = next(
        r
        for r in read(ROOT / "results/SHRT17/pump_balance.csv")
        if r["path"] == "HP" and r["pump"] == "1" and float(r["time_s"]) == 900
    )
    B = float(data["buoy_total_Pa"])
    rotor = -float(data["pump_net_Pa"])
    other = float(data["flow_loss_Pa"])
    for y, legend, items in [
        (518, "부력", [("밀도차", B, "#117775")]),
        (
            591,
            "저항",
            [("정지 회전자", rotor, "#354d72"), ("나머지 유로", other, "#a14e23")],
        ),
    ]:
        x = 153
        text(45, y + 35, legend, 20, 700)
        for label, q, col in items:
            w = 886 * q / (rotor + other)
            out.append(f'<rect x="{x}" y="{y}" width="{w}" height="54" fill="{col}"/>')
            text(
                x + w / 2, y + 34, f"{label}    {q:.2f} Pa", 19, 600, "white", "middle"
            )
            x += w
    text(
        45,
        691,
        f"부력 − 저항 = {B - rotor - other:+.3f} Pa    ·    이 차이가 관성항에 해당한다.",
        18,
        700,
    )
    text(
        45,
        723,
        "회전수 0 rpm, EM 양정 0 Pa. 고정 풀 온도 모델의 계산 결과다.",
        15,
        400,
        "#53697d",
    )
    out.append("</g></svg>")
    (ROOT / "docs/pump_flow.svg").write_text("\n".join(out), encoding="utf8")


if __name__ == "__main__":
    plot()
