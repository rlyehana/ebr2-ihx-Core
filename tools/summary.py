"""저장된 경계 CSV만 읽고 나트륨 물성표와 그래프를 만든다."""

from ports import NAMES, ROOT, read, save

labels = ["하부 플레넘 입구", "상부 플레넘 출구", "Z-pipe 출구", "IHX 1차 출구"]
colors = ["#526582", "#bb4718", "#087a71", "#3367c7"]
keep = (0, 30, 42, 51, 60, 90, 120, 180, 240, 300, 450, 600, 900)
fields = (
    "time_s",
    "stage",
    "T_K",
    "T_C",
    "mdot_kg_s",
    "p_star_Pa",
    "rho_kg_m3",
    "cp_J_kgK",
    "mu_Pa_s",
    "k_W_mK",
)


def diagram(path, case, rows):
    canvas = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1040 615" width="1040" height="615">',
        '<rect width="1040" height="615" rx="12" fill="#f7f9fc"/>',
        '<g font-family="Malgun Gothic, Apple SD Gothic Neo, sans-serif" fill="#182941">',
    ]

    def text(x, y, s, size=15, weight=400, color="#182941", anchor="start"):
        canvas.append(
            f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}">{s}</text>'
        )

    def curve(data, field, t0, t1, y0, y1, x, y, w, h, color):
        points = " ".join(
            f"{x + w * (float(r['time_s']) - t0) / (t1 - t0):.2f},{y + h * (y1 - float(r[field])) / (y1 - y0):.2f}"
            for r in data
            if t0 <= float(r["time_s"]) <= t1
        )
        canvas.append(
            f'<polyline points="{points}" fill="none" stroke="{color}" stroke-width="2.7" stroke-linejoin="round"/>'
        )

    def grid(xs, ys, x, y, w, h):
        for v in ys:
            b = y + h * (ys[-1] - v) / (ys[-1] - ys[0])
            canvas.append(f'<path d="M{x} {b}h{w}" stroke="#ced9e6"/>')
            text(x - 12, b + 5, v, 14, anchor="end")
        for v in xs:
            a = x + w * (v - xs[0]) / (xs[-1] - xs[0])
            text(a, y + h + 22, v, 14, anchor="middle")

    text(
        30,
        36,
        case.replace("SHRT", "SHRT-")
        + "   |   네 지점의 소듐 온도와 상부 플레넘 출구 유량",
        23,
        700,
    )
    text(1008, 35, "계산값   ·   시간 단위 s", 15, 500, anchor="end")
    for j, l in enumerate(labels):
        text(78 + 237 * j, 75, f"0{j + 1}   {l}", 16, 700, colors[j])
    high = 750 if case == "SHRT17" else 900
    grid(range(0, 901, 100), range(550, high + 1, 50), 80, 108, 910, 192)
    text(25, 95, "K", 14, 700)
    for j, r in enumerate(rows):
        curve(r, "T_K", 0, 900, 550, high, 80, 108, 910, 192, colors[j])
    for x, lo, hi, top in [
        (80, 0, 60, 500),
        (573, 60, 900, 500 if case == "NORMAL" else (20 if case == "SHRT17" else 60)),
    ]:
        text(x, 381, f"{lo}–{hi} s     02  유량  [kg/s]", 17, 700)
        grid(
            [0, 15, 30, 45, 60] if lo == 0 else [60, 270, 480, 690, 900],
            range(0, top + 1, top // 4),
            x,
            406,
            417,
            146,
        )
        curve(rows[1], "mdot_kg_s", lo, hi, 0, top, x, 406, 417, 146, colors[1])
    text(
        515,
        601,
        "두 시간 구간 모두 정상 운전점 유지"
        if case == "NORMAL"
        else "좌우 그래프의 시간축과 유량축 범위가 다름",
        14,
        400,
        "#485c75",
        "middle",
    )
    canvas.append("</g></svg>")
    path.write_text("\n".join(canvas), encoding="utf8")


def report(test):
    folder = ROOT / "results" / test
    rows = [read(folder / (name + ".csv")) for name in NAMES[1:]]
    if any(
        len(a) != 1801
        or any(
            float(row["time_s"]) != k * 0.5
            or row["test"] != test
            or int(row["stage"]) != j + 1
            for k, row in enumerate(a)
        )
        for j, a in enumerate(rows)
    ):
        raise ValueError("기준 시간축 또는 시험명 불일치")
    diagram(folder / "trend.svg", test, rows)
    compact = [
        {k: r[k] for k in fields}
        for rr in zip(*rows)
        if float(rr[0]["time_s"]) in keep
        for r in rr
    ]
    save(folder / "ports.csv", compact)
    lines = [
        f"# {test} 네 경계의 계산값",
        "",
        "외부 풀 온도는 "
        + f"{float(rows[0][0]['pool_K']):.3f} K"
        + "로 고정했다. 0.5초 간격으로 계산한 1,801개 시점에서 대표 시각을 뽑았다.",
        "",
        "![네 지점의 온도와 유량](trend.svg)",
        "",
        "[대표 시각 물성 CSV](ports.csv) · [노심 12개 축방향 노드](02_reactor_nodes.csv) · [식과 가정](../../docs/model.md)",
        "",
        "## 출구 물성",
        "",
        "①은 두 펌프 입구관 말단의 유량 가중 환산압이다. 고압·저압관별 압력은 01_pumps.csv에 따로 있다. ④의 환산압은 풀 기준의 잔차이므로 소수 둘째 자리에서 0으로 보인다.",
        "",
        "|시간 s|지점|온도 K|유량 kg/s|환산압 Pa|밀도 kg/m³|비열 J/(kg·K)|점도 mPa·s|열전도도 W/(m·K)|",
        "|---:|:---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for row in compact:
        t = float(row["time_s"])
        if t not in (0, 60, 120, 300, 900):
            continue
        j = int(row["stage"]) - 1
        T, m, p, r, c, u, k = [
            float(row[x])
            for x in (
                "T_K",
                "mdot_kg_s",
                "p_star_Pa",
                "rho_kg_m3",
                "cp_J_kgK",
                "mu_Pa_s",
                "k_W_mK",
            )
        ]
        lines.append(
            f"|{t:g}|{j + 1} {labels[j]}|{T:.2f}|{m:.3f}|{p if abs(p) > 0.005 else 0:.2f}|{r:.2f}|{c:.1f}|{1000 * u:.4f}|{k:.2f}|"
        )
    lines += [
        "",
        "## 네 단계 사이에서 확인할 값",
        "",
        "|시간 s|펌프 1 kg/s|펌프 2 kg/s|우회 합류 전 노심 출구 K|상부 A K|상부 B K|EM 전류 A|EM 양정 Pa|IHX 귀환 − 풀 K|",
        "|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r, b, z, i in zip(*rows):
        t = float(r["time_s"])
        if t in keep:
            v = [
                r["p1_mdot_kg_s"],
                r["p2_mdot_kg_s"],
                b["core_mix_K"],
                b["upper_A_K"],
                b["T_K"],
                z["em_A"],
                z["em_head_Pa"],
                i["return_minus_pool_K"],
            ]
            lines.append(f"|{t:g}|" + "".join(f"{float(value):.2f}|" for value in v))
    q = [r for r in rows[-1] if int(r["low_Pe"])]
    if test == "NORMAL":
        lines += [
            "",
            "## 정상 기준",
            "",
            "SHRT-17의 초기 운전점과 2차측 경계, 출력, 회전수를 900초 동안 그대로 유지했다. 상부 플레넘과 IHX 사이의 차압은 공간에 따른 값으로 남는다. [펌프 수식과 경로별 검산](../../docs/pumps.md)",
            "",
        ]
        (folder / "README.md").write_text("\n".join(lines), encoding="utf8")
        return
    lines += [
        "",
        "## 해석 시 주의할 점",
        "",
        f"IHX 셸측 최소 페클레 수가 30 미만인 시점은 {len(q):,}개다. 처음 해당하는 시각은 {float(q[0]['time_s']):g}초다. 이 구간의 열전달은 적용 범위를 벗어난 외삽이므로 실험 검증과 구분한다.",
        "",
    ]
    if test == "SHRT17":
        lines += [
            "펌프 1 합계 유량의 부호가 37.5~48초에 음수다. 양 펌프 합계는 양수다. 이 역류는 계산에서 발생한 현상이며 분기별 역류 온도는 풀 온도와 같다고 두었다.",
            "",
        ]
    else:
        lines += [
            "보조 EM 펌프가 작동하므로 전체 유량을 자연순환만으로 해석할 수 없다. 840초 이후의 출력과 899.5초 이후의 전류는 각각 마지막 경계값으로 유지했다.",
            "",
        ]
    (folder / "README.md").write_text("\n".join(lines), encoding="utf8")


if __name__ == "__main__":
    for test in ("NORMAL", "SHRT17", "SHRT45R"):
        report(test)
