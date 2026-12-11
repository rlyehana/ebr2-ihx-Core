"""검토표를 읽어 고정 판본의 한글 A4 분석 보고서를 작성한다. Windows 맑은 고딕 및 reportlab 필요."""

from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics as pm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

from ports import ROOT, read
from tools.pump_audit import CASES, OUT

for font, f in [("R", "malgun.ttf"), ("B", "malgunbd.ttf"), ("S", "segoeuib.ttf")]:
    pm.registerFont(TTFont(font, str(Path("C:/Windows/Fonts") / f)))
W, H = A4
dest = ROOT / "output/pdf/EBR-II_pump_pressure_audit.pdf"
dest.parent.mkdir(exist_ok=True, parents=True)
c = Canvas(str(dest), pagesize=A4)
c.setTitle("EBR-II | 주펌프 초기 압력 보정과 정지 회전자 저항 검토")
c.setAuthor("EBR-II 열수력 계산 검토")
ink = "#142F47"
slate = "#435C71"
light = "#ECF2F6"
grid = "#D4E1E7"
teal = "#00746C"
blue = "#1E5FAD"
orange = "#B44221"
mint = "#E3F4EF"
warm = "#FFF0E6"
white = "#FFFFFF"


def box(x, y, w, h, col, r=0):
    c.setFillColor(HexColor(col))
    c.roundRect(x, H - y - h, w, h, r, fill=1, stroke=0)


def line(x, y, u, v, col=grid, lw=0.65):
    c.setStrokeColor(HexColor(col))
    c.setLineWidth(lw)
    c.line(x, H - y, u, H - v)


def text(x, y, s, size=10, col=ink, font="R", align="l", limit=None):
    s = str(s)
    width = pm.stringWidth(s, font, size)
    if limit and width > limit:
        if width > limit * 1.15:
            print("width", page, round(width / limit, 2), s)
        size *= limit / width
        width = limit
    if align == "r":
        x -= width
    elif align == "c":
        x -= width / 2
    if x < 20 or x + width > W - 20:
        print("edge", page, s)
    missing = {ch for ch in s if ord(ch) not in pm.getFont(font).face.charWidths}
    if missing:
        print("glyph", missing, s)
    c.setFont(font, size)
    c.setFillColor(HexColor(col))
    c.drawString(x, H - y, s)


def par(y, rows, size=10.2, dy=17, col=slate, x=37):
    for i, s in enumerate(rows):
        text(x, y + i * dy, s, size, col, limit=523)


def title(n, group, name, sub):
    global page
    page = n
    if n > 1:
        c.showPage()
    box(0, 0, W, 6, teal)
    text(36, 37, "EBR-II    /    PRIMARY PUMPS     •     " + group, 9, teal, "S")
    text(558, 37, "SHRT-17   +   SHRT-45R", 9, slate, "S", "r")
    text(35, 80, name, 21.4, ink, "B", limit=524)
    text(37, 106, sub, 10.7, slate, limit=521)
    line(36, 122, 559, 122)
    line(36, 798, 559, 798)
    text(
        36,
        818,
        "EBR-II    /    ① 주펌프 검토    ·    ANL 공개 보고서의 실험 곡선과 계통 계산 비교",
        8.3,
        slate,
    )
    text(558, 818, f"{n:02d}    /    10", 9, teal, "S", "r")


def sec(y, s):
    box(36, y - 11, 3, 13, teal)
    text(46, y, s, 12.7, ink, "B", limit=513)


def call(y, h, name, rows, warning=False):
    co = orange if warning else teal
    box(36, y, 523, h, warm if warning else mint, 6)
    text(50, y + 22, name, 11.2, co, "B", limit=493)
    for i, row in enumerate(rows):
        text(50, y + 42 + i * 16, row, 9.7, ink, limit=493)


def table(y, headers, rows, widths, hh=25, sz=9.2, align="l", hi=()):
    assert abs(sum(widths) - 523) < 0.01
    for i, row in enumerate([headers] + rows):
        at = y + i * hh
        if i == 0:
            box(36, at, 523, hh, ink)
        elif i in hi:
            box(36, at, 523, hh, mint)
        elif i % 2:
            box(36, at, 523, hh, "#F1F5F8")
        x = 36
        assert len(row) == len(widths)
        for j, (s, w) in enumerate(zip(row, widths)):
            left = j < len(align) and align[j] == "l"
            text(
                x + 7 if left else x + w - 7,
                at + hh * 0.5 + sz * 0.36,
                s,
                sz,
                white if not i else (teal if i in hi else ink),
                "B" if i in hi or i == 0 else "R",
                "l" if left else "r",
                w - 14,
            )
            x += w
    line(36, y + (len(rows) + 1) * hh, 559, y + (len(rows) + 1) * hh)


def key(y, items):
    x = 349
    for s, col in items:
        line(x, y - 3, x + 17, y - 3, col, 2)
        text(x + 23, y, s, 8.4, col, "B")
        x += 104


def graph(y, height, xs, ys, series, shade=None, unit="kg/s", markers=()):
    x = 76
    w = 465

    def X(t):
        return x + w * (t - xs[0]) / (xs[-1] - xs[0])

    def Y(v):
        return y + height * (1 - (v - ys[0]) / (ys[-1] - ys[0]))

    if shade:
        left, right, label = shade
        box(X(left), y, X(right) - X(left), height, warm)
        text(
            (X(left) + X(right)) / 2,
            y + height - 9,
            label,
            8,
            orange,
            "B",
            "c",
            X(right) - X(left) - 4,
        )
    for val in ys:
        line(x, Y(val), x + w, Y(val), grid)
        text(x - 8, Y(val) + 3, f"{val:g}", 8.4, slate, "R", "r")
    for v in xs:
        text(X(v), y + height + 14, f"{v:g}", 8, slate, "R", "c")
    text(37, y - 10, unit, 8.2, slate, "B")
    text(555, y + height + 14, "s", 8, slate)
    line(x, y, x, y + height)
    line(x, y + height, x + w, y + height)
    c.saveState()
    q = c.beginPath()
    q.rect(x, H - y - height, w, height)
    c.clipPath(q, stroke=0, fill=0)
    for data, col, lw in series:
        p = c.beginPath()
        move = True
        for t, v in data:
            if v is None or not xs[0] <= t <= xs[-1]:
                move = True
                continue
            if move:
                p.moveTo(X(t), H - Y(v))
            else:
                p.lineTo(X(t), H - Y(v))
            move = False
        c.setStrokeColor(HexColor(col))
        c.setLineWidth(lw)
        c.drawPath(p, stroke=1)
    for t in markers:
        c.setDash([3, 2])
        line(X(t), y, X(t), y + height, slate, 0.6)
        c.setDash([])
    c.restoreState()


def pair(test, k):
    return [
        (
            [
                (
                    int(r["time_s"]),
                    float(r[k + "_" + typ]) if r[k + "_" + typ] else None,
                )
                for r in paired[test]
            ],
            col,
            thick,
        )
        for typ, col, thick in [("figure", blue, 1.05), ("model", orange, 1.7)]
    ]


def m(test, k, t0=120, t1=899, mode="baseline"):
    return next(
        r
        for r in metrics
        if r["test"] == test
        and r["signal"] == k
        and r["mode"] == mode
        and int(r["start_s"]) == t0
        and int(r["end_s"]) == t1
    )


def summary(label, t, k, t0=120, t1=899, mode="baseline"):
    row = m(t, k, t0, t1, mode)
    return (
        [label]
        + [
            f"{float(row[name]):.3f}"
            for name in ("figure_mean", "model_mean", "bias", "MAE", "RMSE")
        ]
        + [f"{float(row['mean_bias_pct']):+.2f}%"]
    )


def url(y, code, label, target):
    text(37, y, code, 9.5, teal, "B")
    text(84, y, label, 9.5, blue, "B", limit=473)
    c.linkURL(target, (82, H - y - 3, 558, H - y + 11), relative=0, thickness=0)


metrics = read(OUT / "scores.csv")
paired = {t: read(OUT / (t + "_paired.csv")) for t in CASES}
init = read(OUT / "initial.csv")
test17, test45 = CASES
head = ["유로", "실험 평균", "계산 평균", "편향", "MAE", "RMSE", "평균차율"]
width = [93, 80, 80, 60, 60, 65, 85]

title(
    1,
    "FINDINGS",
    "정지 회전자 저항 55%는 무엇을 뜻하나",
    "SHRT-17 900초의 한 고압 경로에서 계산한 손실 분담률이다. 실험에서 직접 측정한 비율은 아니다.",
)
sec(153, "한 경로의 압력수지   /   1번 펌프 → HP → 노심 → Z-pipe → IHX")
for y, l, items in [
    (173, "구동력", [("부력 744.54 Pa", 744.540, teal)]),
    (
        221,
        "저항",
        [
            ("정지 펌프 410.80 Pa", 410.796, ink),
            ("다른 유로 334.10 Pa", 334.097, orange),
        ],
    ),
]:
    text(37, y + 24, l, 11, ink, "B")
    x = 102
    for lab, v, color in items:
        w = 457 * v / 744.893
        box(x, y, w, 38, color)
        text(x + w / 2, y + 24, lab, 10.4, white, "B", "c")
        x += w
par(
    281,
    [
        "정지 펌프가 차지하는 비율은 410.796 / (410.796 + 334.097) = 55.15%다. 부력에서 저항을 빼면",
        "-0.353 Pa가 남는다. 이 값은 유량이 천천히 감소하면서 생긴 관성항이다. 다른 병렬 경로는 더하지 않는다.",
    ],
)
sec(336, "실험과 어느 정도 일치하는가   /   펌프 2 입구관, 120~899초")
table(
    354,
    head,
    [
        summary(l, t, k)
        for l, t, k in [
            ("17   HP", test17, "hp2"),
            ("17   LP", test17, "lp2"),
            ("45R   HP", test45, "hp2"),
            ("45R   LP", test45, "lp2"),
        ]
    ],
    width,
    26,
    9.1,
)
par(
    505,
    [
        "단위는 kg/s다. 실험은 ANL 보고서의 점선 판독값이며 각 시각에 계산값을 짝지었다. 편향은 계산 - 실험,",
        "평균차율은 편향 / 실험 평균이다. 두 시험 모두 780개 시각을 사용했다. 원시 계측 파일과는 구분한다.",
    ],
    9.5,
)
call(
    552,
    93,
    "판정 1   펌프식의 구현은 원문과 일치한다",
    [
        "원식과 기본 함수를 7,204개 운전점에서 대조했다. 다만 계통 코드에는 속도 전환부 보간, 초기 양정",
        "보정과 저속 처리까지 들어 있다. 17의 정지 후에는 초기 양정 보정의 직접 기여가 0이다.",
    ],
)
call(
    659,
    113,
    "판정 2   저항의 실제 분담률과 유량 예측 정확도는 아직 검증되지 않았다",
    [
        "17의 고압 유량이 지속적으로 높고 45R의 저압 유량도 과대 예측한다. 45R에는 별도의 회전자",
        "자유회전 상태가 필요할 수 있다. 공통 펌프 저항 한 개를 조정하는 방식으로 두 유로의 오차를",
        "동시에 설명하기 어렵다. 이번 검토에서는 과도 실험 결과를 이용해 계수를 조정하지 않았다.",
    ],
    True,
)

title(
    2,
    "INITIAL PRESSURE",
    "초기 양정 보정은 왜 필요한가",
    "먼저 같은 위치의 압력을 비교해야 한다. 펌프의 압력 상승량과 토출부의 압력계 눈금은 서로 다르다.",
)
sec(151, "흡입관 손실을 빼면 토출부 기준이 된다")
for x, l, sub in [
    (36, "외부 풀", "환산압 0"),
    (173, "흡입관", "손실 3.128 kPa"),
    (310, "주펌프", "순양정 295.466 kPa"),
    (447, "토출 압력계", "평균 292.338 kPa"),
]:
    box(x, 168, 112, 53, light if x != 447 else mint, 5)
    text(x + 56, 188, l, 10, ink, "B", "c")
    text(x + 56, 208, sub, 8.8, slate, "R", "c", 107)
    if x != 447:
        text(x + 124, 200, "→", 13, teal, "B", "c")
par(
    246,
    [
        "SHRT-17의 압력계는 무유량에서 중력수두가 빠지도록 교정됐다. 원문상의 토출압은 1번 42.9 psi,",
        "2번 41.9 psi다. 현재 모델은 두 펌프를 동일 유량과 대칭 배관으로 단순화해 평균 42.4 psi를 사용한다.",
    ],
)
box(36, 284, 523, 65, mint, 5)
text(48, 306, "목표 순양정 = 42.4 × 6.894757 + 3.128 = 295.466 kPa", 11.4, teal, "B")
text(
    48,
    331,
    "초기 보정량 = 목표 순양정 - 원식 순양정       과도 보정량 = 초기 보정량 × (현재 rpm / 초기 rpm)²",
    9.5,
    ink,
    "B",
    limit=496,
)
sec(380, "초기점의 압력을 나란히 비교하기   /   kPa")
hdr = [
    "시험 · 펌프",
    "원식 양정",
    "원식 토출",
    "실험 토출",
    "양정 보정",
    "보정 후 토출",
    "토출 오차",
]


def pressure_row(r):
    out = [("17" if r["test"] == test17 else "45R") + "  /  " + r["pump"]]
    for k in [
        "raw_pump_Pa",
        "raw_discharge_Pa",
        "ANL_discharge_Pa",
        "offset_Pa",
        "model_discharge_Pa",
        "tap_error_Pa",
    ]:
        out.append(f"{float(r[k]) / 1e3:.3f}" if r[k] else "미측정")
    return out


table(
    396,
    hdr,
    [pressure_row(r) for r in init if r["mode"] == "baseline"],
    [77, 70, 70, 70, 75, 88, 73],
    24,
    9,
)
par(
    536,
    [
        "17의 1번은 원식 토출 오차가 +1.101 kPa였지만 공통값 적용 후 -3.447 kPa가 된다. 2번은",
        "-22.741 kPa에서 +3.447 kPa로 줄어든다. 두 펌프 각각의 실측 토출압을 재현한 결과는 아니다.",
        "45R의 기존 방식은 원식 양정 두 값의 평균이다. 측정된 1번 토출압보다 15.59 kPa 낮다.",
    ],
    9.8,
)
sec(612, "보정항을 제거하고 초기 압력 평형을 다시 풀면")
table(
    627,
    ["조건", "기존 한 대 유량", "무보정 1번", "무보정 2번", "원문 1번 / 2번"],
    [
        ["SHRT-17", "233.015", "252.840", "205.467", "233.18 / 232.85"],
        ["SHRT-45R", "240.320", "259.716", "220.548", "240.49 / 240.15"],
    ],
    [99, 116, 89, 89, 130],
    23,
    9.1,
)
par(
    717,
    [
        "단위는 kg/s다. 초기 온도장과 기존 미상 손실을 그대로 두고 보정만 제거한 진단이다. 보정은 이 모델에서",
        "두 펌프가 공통 입구압을 만족하며 지정된 초기 유량으로 출발하도록 만든다. 실제 펌프의 고유 특성으로",
        "해석할 수 없다. 출처 [1] 11·26쪽, [2] 표 3.3·3.5 및 stage1_pumps.py의 Pumps.__init__.",
    ],
    9.5,
)

title(
    3,
    "GEOMETRY",
    "치수로 계산한 항과 가정한 항",
    "ANL 계통 모델의 등가 유로 치수를 사용했다. 모든 면적·길이가 실물 도면에서 직접 측정된 값은 아니다.",
)
sec(152, "① 펌프 전후관 및 입구관   /   [2] 표 4.26~4.27")
table(
    170,
    ["구간", "길이 m", "면적 m²", "직경 m", "국부 K", "자료 구분"],
    [
        [
            "펌프 흡입·토출관",
            "0.826 + 2.164",
            "0.0722",
            "0.303",
            "0.5",
            "치수 인용, K 가정",
        ],
        ["회전자 유로", "1.074", "0.0722", "0.303", "별도 없음", "관성 길이에 포함"],
        ["HP 입구관", "6.058", "0.0722", "0.303", "1.8", "세 구간 합산"],
        ["LP 넓은 관", "1.214", "0.0186", "0.154", "0.5", "치수 인용, K 가정"],
        ["LP 좁은 관", "13.869", "0.00821", "0.102", "4.2", "두 펌프 공통화"],
    ],
    [113, 95, 73, 60, 65, 117],
    25,
    9.1,
)
par(
    341,
    [
        "HP 길이는 1.979 + 2.870 + 1.209 m, LP 좁은 관은 3.099 + 0.457 + 5.601 + 4.712 m다.",
        "표 4.27의 2번 LP 면적은 0.0082 m²로 표기됐다. 코드는 양쪽에 0.00821 m²를 쓴다. 펌프 전후",
        "마찰 길이는 2.990 m이고 관성 길이는 본체를 더해 4.064 m다. 펌프 손실은 양정곡선에 포함된다.",
    ],
    9.8,
)
box(36, 396, 523, 63, light, 4)
text(
    48,
    417,
    "마찰·국부 손실     F = ( f L / D + K ) m |m| / ( 2 ρ A² )       관성     I = ( L / A ) Δm / Δt",
    10.4,
    ink,
    "B",
)
text(
    48,
    443,
    "m은 질량유량 [kg/s]이다. K와 마찰 상관식은 형상 치수만으로 정해지지 않는다. 두 항의 단위는 Pa다.",
    9.3,
    slate,
    limit=492,
)
sec(493, "다른 구간의 가정도 55%의 분모에 들어간다")
table(
    511,
    ["구간", "출처를 확인한 값", "모델이 추가로 정한 값"],
    [
        [
            "② 노심",
            "유형별 유로, 35군의 정격 분배",
            "고정 병렬 비율, 배플 방출계수 0.65",
        ],
        ["③ Z-pipe", "팀원 배관 모델과 높이", "굽힘·입구 손실식, 고정 풀로의 열손실"],
        ["④ IHX", "열교환기 치수와 유로 높이", "확대·출구 손실식 및 잔여 저항"],
        [
            "계통 공통",
            "초기 유량, 토출압 및 상부 압력",
            "미상 손실을 초기점에서 정하고 유량 제곱으로 환산",
        ],
    ],
    [90, 190, 243],
    24,
    8.9,
    "lll",
)
call(
    656,
    114,
    "SHRT-17 900초 HP에서 미상 손실의 크기",
    [
        "노심 측 잔여 저항은 약 110.63 Pa, 귀환 측은 약 7.55 Pa다. 두 항의 합은 경로 전체 저항의",
        "약 15.9%다. 고압부의 110.63 Pa는 초기 잔여 저항 164,111 Pa에 (10.377 / 399.68)²을 곱한",
        "결과다. 회전자 저항 비율을 독립적으로 검증하려면 이 부분의 저유량 근거도 필요하다.",
    ],
    True,
)


title(
    4,
    "EQUATION CHECK",
    "원문 특성곡선과 코드의 차이",
    "원문 계수 자체, 회전·정지 분기를 바꾸는 처리, 초기 양정 보정을 분리해 검사했다.",
)
sec(154, "NATDEMO 펌프식   /   [1] 식 3.1~3.7")
box(36, 171, 523, 77, mint, 5)
text(
    50,
    195,
    "s = 회전수 / 870 rpm          w = 펌프 한 대의 유량 / 250.2 kg/s",
    11,
    teal,
    "B",
)
text(
    50,
    225,
    "ΔP = 358,530 × [1.174 s² + 0.0818 s w + b₃ sign(w) |w|^b₄]   [Pa]",
    11.4,
    ink,
    "B",
)
table(
    262,
    ["적용 조건", "b₃", "b₄", "구분"],
    [
        ["s > 0.55 w", "-0.2558", "1.9", "회전"],
        ["s ≤ 0.55 w,   w ≥ 0.06", "-0.5923", "1.9", "정지 측 고유량"],
        ["s ≤ 0.55 w,   w < 0.06", "-0.0471", "1.0", "정지 측 저유량"],
    ],
    [206, 85, 65, 167],
    24,
    9.8,
)
par(
    379,
    [
        "식 3.1~3.7을 독립적으로 구현해 팀원의 기본 함수 pump_head와 비교했다. 역류 때는 원문의 부호",
        "처리를 코드와 대조했다. 각 시험 1,801시각 × 펌프 2대, 두 시험 7,204점에서 최대 차이는",
        "1.2E-10 Pa 이하로 수치 반올림 수준이었다. 이 검사는 같은 회전수와 유량을 넣었을 때의 대조다.",
    ],
    9.7,
)
sec(448, "기본 함수 바깥의 처리   /   계산된 유량을 고정하고 항별로 대조")
table(
    464,
    [
        "시험 · 펌프",
        "전환 보간 시각 수",
        "최대 보간차 Pa",
        "최대 시각 s",
        "최대 양정 보정 kPa",
    ],
    [
        ["17   /   1", "0", "0.0", "해당 없음", "4.55"],
        ["17   /   2", "20", "447.2", "43.5", "26.19"],
        ["45R   /   1", "30", "580.0", "68.5", "13.35"],
        ["45R   /   2", "26", "514.8", "67.0", "13.35"],
    ],
    [95, 113, 102, 87, 126],
    22,
    9.1,
)
par(
    598,
    [
        "smooth_head는 양의 회전수·유량에서 전환점 비율 0.9~1.1을 보간한다. 17의 42·51초부터 적용한",
        "0 rpm 처리도 코드의 선택이다. 표 3.1.4.1.1의 900초 값은 0.92·2.44 rpm이다. 45R의 음수 회전수는",
        "0으로 제한한다. 보간과 초기 보정은 0 rpm에서 사라지지만 과거의 열 이력은 남는다.",
    ],
    9.6,
)
call(
    658,
    114,
    "정격 수두의 단위도 확인했다",
    [
        "식 3.7j의 기준은 358,530 Pa다. 표 3.1.4.1.2의 37.7 m를 800°F 소듐 밀도 약 849 kg/m³로",
        "환산하면 약 314 kPa다. 두 수치를 같은 조건의 압력으로 혼용할 수 없어 코드에서는 식의 값을",
        "유지했다. ANL이 제시한 수두 기준의 차이를 초기 보정의 단일 원인으로 단정하지 않았다.",
    ],
)

title(
    5,
    "ROTOR LOSS",
    "저항 분담률은 유량과 경로에 따라 변한다",
    "회전자가 실제로 잠겼는지와 원문 저속식에서 큰 압력손실이 계산되는지는 따로 확인해야 한다.",
)
sec(153, "SHRT-17 900초   /   한 대의 통과 유량 6.08649 kg/s")
par(
    178,
    [
        "정지 저속식의 적용 경계는 0.06 × 250.2 = 15.012 kg/s다. 6.08649 kg/s는 그보다 낮다.",
        "저항 = (358,530 × 0.0471 / 250.2) × 6.08649 = 410.80 Pa다. 이 영역에서 저항은 유량에",
        "선형으로 비례한다. 유량 제곱에 비례하는 국부 손실에 비해 저유량에서 상대적으로 커질 수 있다.",
    ],
)
sec(254, "SHRT-17   /   2번 펌프 경로별 손실 중 정지 펌프의 비율")
key(277, [("HP 고압관", teal), ("LP 저압관", orange)])
rot = read(OUT / "SHRT17_rotor.csv")
graph(
    297,
    130,
    [120, 240, 360, 480, 600, 720, 900],
    [40, 50, 60, 70, 80, 90],
    [
        (
            [
                (float(v["time_s"]), float(v["fraction_pct"]))
                for v in rot
                if v["pump"] == "2" and v["path"] == p
            ],
            col,
            1.6,
        )
        for p, col in [("HP", teal), ("LP", orange)]
    ],
    unit="%",
)
table(
    462,
    ["경로", "120~900초 범위", "900초 분담률", "회전자 저항 Pa", "기타 저항 Pa"],
    [
        ["17   HP", "51.32~61.52%", "55.15%", "410.80", "334.10"],
        ["17   LP", "53.39~82.42%", "58.53%", "410.80", "291.08"],
        ["45R   HP", "42.18~46.30%", "42.97%", "974.68", "1,293.62"],
        ["45R   LP", "43.33~48.58%", "44.30%", "974.68", "1,225.42"],
    ],
    [80, 120, 108, 105, 110],
    21.5,
    9.1,
)
par(
    592,
    [
        "비율 = (-펌프 순양정) / (-펌프 순양정 + 경로 마찰 및 국부 손실). 부력, EM 양정, 관성은 분모에서",
        "제외한다. 표의 45R 값은 현 코드가 회전수를 0으로 처리했을 때의 조건부 결과다.",
    ],
    9.6,
)
call(
    645,
    128,
    "후속 ANL 검증 모델과의 중요한 차이   /   [2] 4.7.3절, [3] 7쪽",
    [
        "ANL의 SAS4A/SASSYS-1 해석은 17에서 잠김, 45R에서 자유회전을 허용하도록 임계값을 정했다.",
        "두 시험 모두의 회전자가 실제로 잠겼다는 직접 측정은 아니다. 2015년 연구의 잠김 계수 3.6은",
        "별도 상사 펌프 모델에 사용한 값이다. NATDEMO의 b₃ 또는 현재 배관 K로 대입할 근거가 없다.",
        "따라서 17에서 상당한 저항이 생기는 설명은 가능하지만 55% 자체를 실험으로 확정할 수 없다.",
    ],
    True,
)

for num, t in [(6, test17), (7, test45)]:
    is17 = t == test17
    title(
        num,
        "FLOW VALIDATION",
        "SHRT-17   |   전환기와 후반의 오차가 반대다"
        if is17
        else "SHRT-45R   |   합계가 저압관 오차를 가린다",
        "ANL 그림 5.1·5.3의 2번 펌프 입구관 실험 점선과 기준 계산을 같은 시각에 대조했다."
        if is17
        else "ANL 그림 5.18·5.19에서 실험 점선만 읽었다. 계산에는 측정 총출력 경계와 EM 전류가 들어간다.",
    )
    sec(152, "HP 감속   /   세로 점선은 코드의 0 rpm 시점")
    key(151, [("실험 판독", blue), ("기준 계산", orange)])
    graph(
        178,
        100,
        [0, 20, 40, 60, 80, 100, 120],
        [0, 50, 100, 150, 200, 250],
        pair(t, "hp2"),
        markers=(42, 51) if is17 else (93.5, 98.5),
    )
    sec(322, "HP   /   저유량 구간 확대")
    graph(
        346,
        105,
        [120, 240, 360, 480, 600, 720, 900],
        [2, 3, 4, 5, 6, 7] if is17 else [9, 11, 13, 15, 17],
        pair(t, "hp2"),
    )
    sec(494, "LP   /   저유량 구간 확대")
    graph(
        515,
        97,
        [120, 240, 360, 480, 600, 720, 900],
        [0, 0.5, 1, 1.5, 2, 2.5] if is17 else [0, 0.5, 1, 1.5, 2, 2.5, 3],
        pair(t, "lp2"),
    )
    table(
        646,
        head,
        [
            summary(k, t, "hp2", s, e)
            for k, s, e in (
                [("HP 0~50", 0, 50), ("HP 51~119", 51, 119)]
                if is17
                else [("HP 0~98", 0, 98), ("HP 99~119", 99, 119)]
            )
        ]
        + [summary("합 120~899", t, "sum2")],
        width,
        20.5,
        8.9,
    )
    if is17:
        par(
            748,
            [
                "51초 HP는 실험 12.08, 계산 4.62 kg/s다. 이후 방향이 바뀌어 120~899초 780점 중 776점에서",
                "계산이 높다. 900초 한 점의 +9.30%만 보면 구간 평균 +22.66%의 과대 예측을 놓친다.",
            ],
            9.65,
        )
    else:
        par(
            748,
            [
                "120~899초 LP는 780점 모두 계산이 높다. HP 평균 오차는 -0.112 kg/s지만 MAE는 0.426 kg/s다.",
                "LP는 평균 +0.675 kg/s다. HP와 LP 합계는 2번 펌프의 두 입구관 합으로 전 노심 유량과 다르다.",
            ],
            9.65,
        )


title(
    8,
    "TEMPERATURE",
    "온도 피크가 비슷해도 시각은 다르다",
    "고정 풀의 하부 온도와 과도 열 응답을 분리했다. 미기록 구간은 연결하지 않았다.",
)
sec(154, "SHRT-17   /   노심 출구 비교")
key(154, [("실험 판독", blue), ("기준 계산", orange)])
graph(
    179,
    126,
    [0, 123, 246, 450, 600, 750, 900],
    [640, 660, 680, 700, 720, 740, 760],
    pair(test17, "hot"),
    unit="K",
    markers=(123, 246),
)
par(
    340,
    [
        "51~900초 범위에서 실험 보조 신호의 최고점은 746.01 K, 123초다. 계산의 노심 혼합 출구는",
        "743.76 K, 246초로 2.25 K 낮고 123초 늦다. 보조 계측 신호를 만든 집합체 조합이 공개되지 않아",
        "위치와 가중치가 같은 신호로 단정할 수 없다. 이 시험의 Z-pipe 입구 온도는 기록되지 않았다.",
    ],
    9.65,
)
sec(418, "SHRT-45R   /   Z-pipe 입구와 상부 플레넘 출구")
graph(
    444,
    122,
    [0, 100, 200, 300, 450, 600, 750, 900],
    [660, 700, 740, 780, 820, 860, 900],
    pair(test45, "hot"),
    shade=(70, 200, "결측"),
    unit="K",
)
par(
    600,
    [
        "계산 최고점은 881.01 K, 139.5초다. 이 시각은 계측 공백에 들어가므로 실험 피크의 크기와 시각을",
        "산출하지 않았다. 보수적으로 70~200초를 제외했다. 나머지 770개 시각에서 RMSE는 19.85 K다.",
    ],
    9.6,
)
table(
    647,
    ["구간", "HP 입구 RMSE", "LP 입구 RMSE", "출구 비교 RMSE", "해석 한계"],
    [
        ["17  120~899 s", "0.93 K", "1.98 K", "15.19 K", "보조 계측 조합 불명"],
        ["45R  120~899 s", "1.85 K", "2.03 K", "18.36 K", "출구 유효 699점"],
    ],
    [107, 92, 92, 107, 125],
    23,
    9,
)
par(
    740,
    [
        "하부 입구는 풀 온도 고정과 펌프 발열 제외 때문에 시간에 따라 변하지 않는다. 작은 입구 오차만으로",
        "열수력 과도응답까지 검증됐다고 판단할 수 없다. [2] 그림 5.4, 5.14, 5.20 및 2.3절 참고.",
    ],
    9.6,
)

title(
    9,
    "CROSS-CHECK",
    "원문 입력을 반영하면 오차가 줄어드나",
    "기존 결과는 유지했다. 45R의 누락된 초기 압력과 시험별 분배를 반영한 별도 계산 두 개를 비교한다.",
)
sec(151, "45R의 초기 경계조건   /   [1] 26쪽 및 [2] 표 3.5")
table(
    166,
    ["조건", "토출압 kPa", "상부 kPa", "HP 합 kg/s", "LP 합 kg/s"],
    [
        ["A   기존 기준", "272.89", "46.64", "412.20", "67.31"],
        ["B   압력 반영", "288.48", "44.88", "412.20", "67.31"],
        ["C   압력과 분배 반영", "288.48", "44.88", "404.50", "75.01"],
    ],
    [151, 96, 88, 94, 94],
    23,
    9.3,
)
par(
    280,
    [
        "45R 1번 토출 41.84 psi, 상부 6.51 psi를 사용했다. 2번 토출은 미측정이라 1번과 같다고 둔다.",
        "C는 표 3.5의 HP 404.51, LP 75.01 kg/s를 기존 합계에 정규화하고 우회 3.89 kg/s를 반영했다.",
        "대칭 펌프 가정은 유지했다. 0초에서 기존 절차로 잔여 저항을 재산정하고 이후 계수는 고정했다.",
    ],
    9.7,
)
sec(349, "120~899초   /   실험 평균 대비 편향과 RMSE")
data = []
for name, mode in [
    ("A  기존 기준", "baseline"),
    ("B  압력", "pressure45"),
    ("C  압력과 분배", "source45"),
]:
    hp, lp, total, hot = [
        m(test45, k, mode=mode) for k in ("hp2", "lp2", "sum2", "hot")
    ]
    data.append(
        [name]
        + [f"{float(q['mean_bias_pct']):+.2f}%" for q in (hp, lp, total)]
        + [f"{float(total['RMSE']):.3f}", f"{float(hot['RMSE']):.2f}"]
    )
table(
    365,
    ["조건", "HP", "LP", "관 합계", "합 RMSE kg/s", "출구 RMSE K"],
    data,
    [112, 66, 69, 79, 99, 98],
    23,
    9.1,
)
par(
    477,
    [
        "B에서는 합산 유량 RMSE가 줄지만 온도 RMSE는 커진다. C에서는 저압관 오차가 더 커졌다.",
        "원문 입력의 물리적 근거와 실험 일치도를 따로 평가해야 한다. 결과에 맞춰 기준을 교체하지 않았다.",
    ],
    9.7,
)
sec(539, "저항 하나로 HP와 LP를 동시에 설명할 수 있는가")
table(
    555,
    ["시험", "원식 저항 Pa", "HP 요구 Pa", "LP 요구 Pa", "HP - LP Pa"],
    [
        ["SHRT-17", "382.09", "472.25", "350.83", "+121.41"],
        ["SHRT-45R", "946.15", "946.11", "1,515.19", "-569.08"],
    ],
    [103, 105, 105, 105, 105],
    23,
    9.2,
)
par(
    646,
    [
        "계산 870초 온도장과 해당 EM 양정을 고정했다. 840~899초의 관별 실험 평균을 두 펌프에 대칭으로",
        "넣고 관성을 0으로 둔 뒤, 부력 + EM 양정 - 나머지 유로 손실로 필요한 회전자 저항을 역산했다.",
        "펌프 2의 관측으로 펌프 1을 직접 알 수 없으므로 위 값은 조건부 진단이다. 실제 차압 측정값이 아니다.",
    ],
    9.65,
)
call(
    708,
    68,
    "같은 회전자에 두 개의 다른 저항을 줄 수는 없다",
    ["분기별 손실, 온도장, 유량 분배와 대칭 가정을 먼저 점검해야 한다."],
    True,
)

title(
    10,
    "METHODS  AND  SOURCES",
    "검산 범위와 다음 검토 순서",
    "입력·계산·관측을 구분하고, 모델의 구현과 실험 예측력을 따로 평가했다.",
)
sec(151, "시간간격 검산   /   120~899초의 평균 절대 차이")
table(
    167,
    ["조건", "HP2 kg/s", "LP2 kg/s", "출구 K"],
    [
        ["17   시간간격 0.5 → 0.25 s", "0.00306", "0.00117", "0.095"],
        [
            "17   실험 대비 기준 MAE",
            "1.025",
            "0.140",
            f"{float(m(test17, 'hot')['MAE']):.2f}",
        ],
        ["45R   시간간격 0.5 → 0.25 s", "0.00180", "0.00034", "0.028"],
        [
            "45R   실험 대비 기준 MAE",
            "0.426",
            "0.675",
            f"{float(m(test45, 'hot')['MAE']):.2f}",
        ],
    ],
    [220, 100, 100, 103],
    22,
    9.25,
)
par(
    297,
    [
        "시간간격을 절반으로 했을 때의 변화는 실험과의 차이보다 작았다. 비교는 같은 1초 시각에서 수행했다.",
        "45R 온도는 수치 검산 780점, 실험 대조는 결측 제외 699점이다. 시간간격 두 개로 수렴 차수를",
        "확정하지는 않았다. 저유량에서 IHX 셸측 Pe가 30 미만이면 기존 열전달식 적용 범위를 벗어난다.",
    ],
    9.6,
)
sec(366, "관측값과 오차를 읽는 방법")
par(
    389,
    [
        "[2]의 점선 벡터 좌표를 1초 간격으로 선형 보간했다. 실선인 SAS4A/SASSYS-1 예측은 제외했다.",
        "유량 전체 그림과 확대 그림을 120~900초에 대조한 평균 절대 차이는 최대 0.006 kg/s였다.",
        "두 그림은 같은 기록을 그린 것이므로 이 차이는 추출 일관성만 나타낸다. 1초 표본은 독립 실험이 아니다.",
        "계측은 2번의 HP·LP 전자기 유량계다. 1번과 Z-pipe 전자기 유량계는 시험 전 고장으로 직접 비교가",
        "불가능했다. 45R의 측정 총출력은 입력이다. NORMAL은 17 초기점을 유지한 계산 검산이다.",
    ],
    9.7,
)
box(36, 477, 523, 55, light, 5)
text(
    47,
    498,
    "오차 e = 계산 - 실험       편향 = 평균(e)       MAE = 평균(|e|)       RMSE = 제곱오차 평균의 제곱근",
    9.5,
    ink,
    "B",
    limit=501,
)
text(
    47,
    519,
    "평균차율 = 100 × 평균(e) / 평균(실험)     저유량에서 불안정한 시각별 상대오차의 평균은 사용하지 않았다.",
    9.1,
    slate,
    limit=501,
)
sec(561, "검토 우선순위")
par(
    584,
    [
        "1   45R의 회전자 자유회전 조건과 저압관의 유량 분배를 먼저 확인한다. 잠김 판정과 회전수 경계를 분리한다.",
        "2   17의 상부 플레넘 성층, Z-pipe 유입 온도와 IHX 저유량 열전달을 확인해 부력 편향을 평가한다.",
        "3   회전자 차압·샤프트 속도와 동시 유량 기록을 확보하면 손실 분담률을 별도 검증한다.",
    ],
    9.65,
)
sec(655, "근거 문서   /   제목을 누르면 원문으로 이동")
url(
    679,
    "[1]",
    "ANL-ARC-226 Rev.1 (2012)   ·   본문 11, 14~17, 26, 29쪽   ·   식 3.1~3.7",
    "https://publications.anl.gov/anlpubs/2012/06/73647.pdf#page=31",
)
url(
    701,
    "[2]",
    "ANL/NSE-22/11 Rev.2 (2023)   ·   2.3, 4.7.3, 5.1~5.2절   ·   표 3.3, 3.5, 4.26~4.27",
    "https://publications.anl.gov/anlpubs/2023/04/181948.pdf#page=152",
)
url(
    723,
    "[3]",
    "Sumner & Moisseytsev (2015)   ·   NURETH-16 13060   ·   회전자 잠김 해석 및 그림 3~4",
    "https://glc.ans.org/nureth-16/data/papers/13060.pdf#page=7",
)
url(
    745,
    "[4]",
    "SAS4A/SASSYS-1 5.7.1   ·   Pumps   ·   상사 모델 식 5.3-105 및 EBR-II 모델",
    "https://sas-doc.nse.anl.gov/5.7.1/Part02/Ch05/hydra-pump.html",
)
text(
    37,
    778,
    "기준 코드 cc4ba87   /   검산 CSV와 재실행 방법은 review/pumps 폴더에 있다.",
    8.9,
    slate,
)
c.save()
print(dest.name)
