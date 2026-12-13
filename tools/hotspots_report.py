"""Build the Korean PDF accompanying the R–Z sensitivity results."""

import argparse
import csv
from pathlib import Path
import os

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (
    Image,
    PageBreak,
    Paragraph,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)


ROOT = Path(__file__).resolve().parents[1]
BLUE = colors.HexColor("#135F98")
INK = colors.HexColor("#142E3E")
SUB = colors.HexColor("#415B6C")
ICE = colors.HexColor("#EDF4F9")
GRAY = colors.HexColor("#D6E0E7")
NIST = "https://nvlpubs.nist.gov/nistpubs/TechnicalNotes/NIST.TN.2273.pdf#page=41"
IAEA = "https://www-pub.iaea.org/MTCD/Publications/PDF/TE-1819_web.pdf#page=69"
ANL = "https://publications.anl.gov/anlpubs/2023/04/181948.pdf#page=170"
GH = "https://github.com/rlyehana/ebr2-ihx-Core"
AUDIT_URL = GH + "/blob/main/results/transient-rz/peak-audit/"
MOOSE_DATA = "https://raw.githubusercontent.com/idaholab/moose/next/modules/subchannel/validation/EBR-II/"


def fonts():
    path = Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts"
    pdfmetrics.registerFont(TTFont("KR", str(path / "malgun.ttf")))
    pdfmetrics.registerFont(TTFont("KRB", str(path / "malgunbd.ttf")))
    pdfmetrics.registerFontFamily("KR", normal="KR", bold="KRB")


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def phrase(text, size=10.6, leading=17.6, bold=False, shade=INK, after=8):
    style = ParagraphStyle(
        "Korean",
        fontName="KRB" if bold else "KR",
        fontSize=size,
        leading=leading,
        textColor=shade,
        wordWrap="CJK",
        spaceAfter=after,
    )
    return Paragraph(text, style)


def title(text):
    return phrase(text, 26, 33, True, after=12)


def section(text):
    return phrase(text, 15, 21, True, after=7)


def source(label, uri):
    return phrase(f'<a href="{uri}" color="#135F98">{label}</a>', 8.8, 13)


def table(header, rows, widths):
    contents = [
        [
            phrase(
                str(cell), 9.4, 13.7, i == 0, colors.white if i == 0 else INK, after=0
            )
            for cell in row
        ]
        for i, row in enumerate([header, *rows])
    ]
    out = Table(contents, colWidths=widths, hAlign="LEFT", repeatRows=1)
    out.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), BLUE),
                ("ROWBACKGROUNDS", (0, 1), (-1, -1), [ICE, colors.white]),
                ("LINEBELOW", (0, 1), (-1, -1), 0.45, GRAY),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 8),
                ("TOPPADDING", (0, 0), (-1, -1), 7),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ]
        )
    )
    return out


def footer(canvas, doc):
    width, height = A4
    canvas.setStrokeColor(GRAY)
    canvas.line(42, height - 38, width - 42, height - 38)
    canvas.line(42, 38, width - 42, 38)
    canvas.setFont("KR", 8.5)
    canvas.setFillColor(SUB)
    canvas.drawString(42, height - 29, "EBR-II  /  사고 중 국부 발열과 온도")
    canvas.drawString(42, 24, "신연료 2군 상수와 시험 출력 경계를 사용한 민감도 계산")
    canvas.drawRightString(width - 42, 24, f"{doc.page:02d}")


def result_page(case, directory):
    peaks = {r["signal"]: r for r in read(directory / "peak_summary.csv")}
    states = read(directory / "rz_history.csv")
    signals = (
        ("fuel_center_est", "전체 연료 중심 추정 최대"),
        ("driver_mean", "Driver 연료 평균 최대"),
        ("driver_clad", "Driver 피복관 노드 최대"),
        ("bulk", "전체 벌크 소듐 최대"),
    )
    rows = []
    for key, name in signals:
        r = peaks[key]
        rows.append(
            [
                name,
                f"{float(r['temperature_K']):.2f}",
                f"{float(r['time_s']):g}",
                f"{r['group']} · {r['assembly_type']}",
                f"{100 * float(r['z_center_m']):.2f}",
            ]
        )
    min_rho = min(float(r["density_ratio_min"]) for r in states)
    max_rho = max(float(r["density_ratio_max"]) for r in states)
    variation = max(float(r["max_fixed_shape_change_pct"]) for r in states)
    return [
        title(f"{case}  /  최고 온도를 찾은 시각"),
        phrase(
            "각 온도는 0~900초 전체 적분에서 0.5초마다 비교했다. 표의 z는 가열부 하단 기준이다."
        ),
        table(
            ["평가 위치와 물리량", "최고 [K]", "시각 [s]", "채널 그룹", "z [cm]"],
            rows,
            [173, 71, 70, 112, 79],
        ),
        Spacer(1, 15),
        Image(str(directory / "overview.png"), width=501, height=299),
        Spacer(1, 10),
        phrase(
            f"소듐 밀도 비는 {min_rho:.4f}~{max_rho:.4f}였다. 초기 축방향 열원 분율에 대한 "
            f"최대 상대 변화는 {variation:.3f}%다. 온도 그림은 전체 연료 최고치에 가장 가까운 저장 프레임이고 "
            "오른쪽 시계열의 꼭짓점 표시는 전체 적분에서 찾아낸 정확한 샘플 시각이다."
        ),
        source(
            "GitHub의 애니메이션과 결과 CSV",
            GH + "/tree/main/results/transient-rz/" + case.replace("-", ""),
        ),
    ]


def peak_recheck(audit):
    rows = [r for r in read(audit / "timestep_peaks.csv") if r["mode"] == "rz"]
    trials = {
        name: sorted(
            (r for r in rows if r["case"] == name.replace("-", "")),
            key=lambda r: float(r["dt_s"]),
        )
        for name in ("SHRT-17", "SHRT-45R")
    }
    best = [(case, group[0]) for case, group in trials.items()]
    peaks = [
        [
            case,
            f"{float(r['peak_fuel_center_K']):.2f}",
            f"{float(r['time_s']):.2f}",
            f"{r['assembly_type']} {r['group']}<br/>{100 * float(r['z_center_m']):.2f} cm",
            f"{r['dt_s']} / {r['end_s']}",
        ]
        for case, r in best
    ]
    spread = []
    for case, group in trials.items():
        spread.append(
            [
                case,
                " → ".join(
                    f"{float(r['peak_fuel_center_K']):.2f}" for r in reversed(group)
                ),
                f"{float(group[0]['peak_fuel_center_K']) - float(group[1]['peak_fuel_center_K']):+.2f}",
            ]
        )
    replay = {
        (r["dt_s"], r["flow_source"], r["inlet_source"], r["heat_source"]): float(
            r["peak_K"]
        )
        for r in read(audit / "partial25_replay.csv")
    }
    original = replay["0.5", "coarse", "coarse", "coarse"]
    exchanged = replay["0.5", "fine", "fine", "fine"]
    fine = replay["0.125", "fine", "fine", "fine"]
    tests = [
        ("채널 유량만 교체", ("0.5", "fine", "coarse", "coarse")),
        ("활성부 입구 온도만 교체", ("0.5", "coarse", "fine", "coarse")),
        ("발열 이력만 교체", ("0.5", "coarse", "coarse", "fine")),
        ("세 입력 모두 교체", ("0.5", "fine", "fine", "fine")),
    ]
    effects = []
    for name, key in tests:
        value = replay[key]
        delta = value - original
        effects.append(
            [
                name,
                f"{value:.2f}",
                f"{delta:+.2f}" if abs(delta) >= 0.001 else "절댓값 0.001 미만",
            ]
        )

    return [
        PageBreak(),
        title("연료 중심 최고온도 재검토"),
        phrase(
            "두 시험의 0~900초 기본 적분에서 찾은 최고점 주변을 더 작은 시간 간격으로 "
            "재계산했다. 아래 값은 동일한 신연료 근사 모델의 연료 중심 추정값이다. z는 가열부 하단 기준이다."
        ),
        table(
            ["시험", "계산 최고 [K]", "시각 [s]", "그룹 · z", "간격 / 종료 [s]"],
            peaks,
            [84, 94, 77, 140, 110],
        ),
        Spacer(1, 12),
        section("시간 간격을 줄였을 때의 수렴"),
        table(
            ["시험", "0.5초부터 단계별 최고온도 [K]", "마지막 증분 [K]"],
            spread,
            [83, 307, 115],
        ),
        Spacer(1, 12),
        section("SHRT-17에서 6.7 K가 오른 이유"),
        phrase(
            f"시간 간격을 0.5초에서 0.125초로 줄이면 그룹 25의 최고치가 "
            f"{original:.2f} K에서 {fine:.2f} K로 {fine - original:.2f} K 올라갔다. "
            "0.5초 열전달 적분에 세분화 계산의 입력을 하나씩 교체해 영향을 확인했다."
        ),
        table(
            ["0.5초 열전달 계산의 입력 변경", "최고 [K]", "기준과 차이 [K]"],
            effects,
            [265, 99, 141],
        ),
        Spacer(1, 10),
        phrase(
            f"세 입력을 교체한 상태에서 열전달 적분 간격도 줄이자 {fine - exchanged:.2f} K가 더 올랐다. "
            "가장 큰 원인은 저유량 구간의 채널 유량 이력 차이다. 최고점 부근의 최소 Pe는 약 2.3으로 "
            "코드가 사용하는 Mikityuk 상관식 적용 하한 30보다 낮다. 저유량 열전달 외삽에 따른 불확실성은 수치 수렴과 별개다."
        ),
        source("시간 간격별 피크 CSV", AUDIT_URL + "timestep_peaks.csv"),
        source(
            "그룹 25 유량·입구온도·발열 교체 계산", AUDIT_URL + "partial25_replay.csv"
        ),
    ]


def experimental_recheck(audit):
    rows = [
        [
            r["case"].replace("SHRT", "SHRT-"),
            f"{float(r['sensor_reference_peak_K']):.2f} / {float(r['sensor_reference_peak_s']):.2f}",
            f"{float(r['bulk_sampled_peak_K']):.2f} / {float(r['bulk_sampled_peak_s']):g}",
        ]
        for r in read(audit / "xx09_sensor_peak_context.csv")
    ]
    return [
        PageBreak(),
        title("실험 대조와 남은 한계"),
        phrase(
            "XX09의 가열부 하단에서 약 32.2 cm인 TTC-31 공개 계측 곡선을 비교했다. "
            "실험 신호는 한 지점의 국부 소듐 온도이며, 계산값은 같은 높이에서 보간한 그룹 22의 단면 평균 소듐 온도다."
        ),
        table(
            ["시험", "실험 TTC-31 최고 [K / s]", "계산 G22 벌크 최고 [K / s]"],
            rows,
            [90, 201, 214],
        ),
        Spacer(1, 9),
        Image(str(audit / "peak_and_sensor_checks.png"), width=495, height=318),
        Spacer(1, 7),
        phrase(
            "SHRT-45R에서 계산 벌크 피크는 TTC-31 피크보다 약 37초 늦었다. "
            "TTC-31 계측 지점은 최고온도를 추정한 G32 연료 중심과 물리량 및 위치가 다르므로 "
            "두 온도가 수치상 가깝다는 사실만으로 최고 연료온도를 검증할 수 없다.",
            size=9.9,
            leading=15.3,
        ),
        section("현재 모델의 계산값으로 보고하는 범위"),
        phrase(
            "129C·138B의 집합체별 연소 핵종 조성과 제어봉 위치별 2군 상수 원본이 확보되지 않았다. "
            "시간 간격의 영향은 정량화했지만 실제 장전에 따른 공간 발열 재분포와 가장 뜨거운 실제 핀은 "
            "아직 검증되지 않았다. 두 최고값은 현 모델 계산값으로 기록하며 비등·피복 손상·안전 한계 판정은 보류한다.",
            size=9.9,
            leading=15.3,
        ),
        source("INL XX09 TTC-31 공개 곡선 · SHRT-17", MOOSE_DATA + "TTC-31_EXP.csv"),
        source("INL XX09 TTC-31 공개 곡선 · SHRT-45R", MOOSE_DATA + "TTC-31_EXP45.csv"),
        source(
            "ANL-ARC-228 Rev.1 · 연료 및 블랭킷 전자 부록 안내",
            "https://publications.anl.gov/anlpubs/2018/05/143362.pdf#page=53",
        ),
    ]


def build(results, target):
    fonts()
    audit = results / "peak-audit"
    story = [
        title("사고 중 EBR-II 노심의<br/>국부 발열과 온도"),
        phrase(
            "SHRT-17 · SHRT-45R  /  0~900초 소듐 밀도 민감도", 12.5, 20.0, True, BLUE
        ),
        section("무엇을 다시 계산했는가"),
        phrase(
            "신연료 근사 모형의 R–Z 2군 기본모드를 매 0.5초 다시 풀었다. 6개 반경 물성 영역을 각각 둘로 나누고 "
            "축방향은 12셀로 두었다. 열수력의 35개 등가 채널은 기존 유량·열저장·피복관 모형에 연결했다. "
            "R–Z 중성자 모델의 가열 높이는 34.29 cm, 열수력 모델의 가열 높이는 36.90 cm다. "
            "두 격자는 무차원 높이로 대응시켰다."
        ),
        section("열수력에서 중성자 계산으로, 다시 열원으로"),
        table(
            ["단계", "입력과 계산"],
            [
                [
                    "1. 소듐 온도",
                    "직전 시간의 Driver·반사체·블랭킷 냉각재 온도를 위치별로 평균해 소듐 밀도로 바꾼다.",
                ],
                [
                    "2. 군상수",
                    "600 K 기준에서 소듐 원자밀도 100%와 85%인 OpenMC 두 상태를 선형 보간한다. 나머지 재료의 원자밀도는 고정한다.",
                ],
                [
                    "3. R–Z 기본모드",
                    "두 군의 확산·흡수·산란·핵분열 연산자를 조립하고 Lφ = Fφ/k를 푼다. φ는 기준화한 공간 분포로 출력한다.",
                ],
                [
                    "4. 열원 재배분",
                    "새 축방향 핵분열 형상과 초기 형상의 비를 기존 높이별 분율에 곱하고 합을 1로 맞춘다. 시험의 총출력 시간표를 곱해 W 단위 열원을 전달한다.",
                ],
            ],
            [130, 375],
        ),
        Spacer(1, 16),
        section("온도와 출력의 의미"),
        phrase(
            "연료 중심 추정은 셀의 평균 연료 온도에 균일발열 원통의 q''' r²/(8k)를 더한 값이다. "
            "피복관은 대표 전도 노드 온도이며 소듐은 단면 벌크값이다. 시각별 총열원에는 붕괴열도 들어 있으므로 "
            "이를 중성자속 크기로 환산하지 않았다. 출력 진폭에는 시험 시간표를 사용한다."
        ),
        phrase(
            "실제 129C·138B 장전 조성, 제어봉의 과도 위치 효과, 연소상태별 군상수, 지연중성자 시간항과 "
            "축·반경 팽창은 이 근사에서 빠져 있다. 계산된 k는 신연료 대용 기본모드의 특성치다.",
            10.3,
            17,
            True,
            BLUE,
        ),
        source("ANL SHRT-45R의 실험 출력 경계 비교", ANL),
    ]
    if audit.is_dir():
        story.append(
            phrase(
                "정밀 시간 간격 재검토에서는 SHRT-17 931.43 K, SHRT-45R 979.26 K를 "
                "현재 모델의 최고 연료 중심 추정값으로 정리했다. 계산 구간과 실험 대조는 5~6쪽에 있다.",
                10.3,
                17,
                True,
                BLUE,
            )
        )
    story.append(PageBreak())
    for case in ("SHRT-17", "SHRT-45R"):
        story.extend(result_page(case, results / case.replace("-", "")))
        story.append(PageBreak())

    check = read(results / "verification.csv")
    row_values = [
        (
            r["case"],
            f"{float(r['fixed_driver_peak_K']):.2f}",
            f"{float(r['rz_driver_peak_K']):.2f}",
            f"{float(r['fine_driver_peak_K']):.2f}",
            f"{float(r['finer_driver_peak_K']):.2f}",
        )
        for r in check
    ]
    story.extend(
        [
            title("온도 기준과 계산 검증"),
            section("고정 발열 분포와 시간 간격 비교"),
            table(
                [
                    "시험",
                    "고정 분포 [K]",
                    "R–Z 0.5 s [K]",
                    "R–Z 0.25 s [K]",
                    "R–Z 0.125 s [K]",
                ],
                row_values,
                [88, 103, 101, 103, 110],
            ),
            Spacer(1, 12),
            phrase(
                "비교량은 Driver 연료 중심 추정 최고다. 기준 및 R–Z의 기본 적분은 900초까지, "
                "짧은 간격 검사는 두 시험의 기본 적분 피크를 포함하는 0~200초에서 수행했다. "
                "R–Z 고유방정식 잔차, 열원 적분, 기존 질량·압력·열수지 검사를 함께 적용했다."
            ),
            phrase(
                "0.125초 검사에서 모든 연료 그룹을 비교한 최고점은 "
                + "와 ".join(
                    f"{r['case']} {float(r['finest_peak_s']):g}초의 {float(r['finer_full_pin_peak_K']):.2f} K"
                    for r in check
                )
                + "다. SHRT-17의 최고치는 기본 시간 간격에서 약 6.7 K 낮게 계산됐다."
            ),
            section("어떤 위험 온도와 비교할 수 있는가"),
        ]
    )
    screen = []
    for case in ("SHRT17", "SHRT45R"):
        found = {r["signal"]: r for r in read(results / case / "peak_summary.csv")}
        cool = float(found["bulk"]["temperature_K"])
        fuel = float(found["fuel_center_est"]["temperature_K"])
        screen.append(
            [
                case,
                f"{cool:.2f}",
                f"{1156.09 - cool:.2f}",
                f"{fuel:.2f}",
                f"{1200 - fuel:.2f}",
            ]
        )
    story.extend(
        [
            table(
                [
                    "시험",
                    "벌크 Na 최고 [K]",
                    "정상 비점과 차이 [K]",
                    "연료 중심 [K]",
                    "1200 K와 차이 [K]",
                ],
                screen,
                [81, 105, 108, 103, 108],
            ),
            Spacer(1, 13),
            phrase(
                "소듐 비교선은 1기압의 정상 비점 1156.09 K다. 국부 압력과 벽면 온도가 필요한 비등 판정에는 "
                "별도 검토가 필요하다. 1200 K는 IAEA 비교 보고서가 제시한 U-5Fs 고상선의 하한 참고치다. "
                "피복관 손상은 연소도·열이력과 연료-피복관 상호작용에 달려 있으며 이 계산은 해당 손상 기준을 평가하지 않는다."
            ),
            source("NIST TN 2273 · 나트륨 정상 비점", NIST),
            source("IAEA-TECDOC-1819 · SHRT-45R 그림 38과 U-5Fs 고상선 참고", IAEA),
            section("실험 대조의 범위"),
            phrase(
                "유량과 출구 온도의 실험 곡선 비교는 시나리오별 metrics.csv에 있다. 대표 핀 내부 최고온도를 "
                "같은 위치에서 직접 확인한 계측은 이 비교에 없다. 신연료 대용 결과는 시험 중 안전 한계 충족을 입증하는 근거로 사용하지 않는다."
            ),
            source(
                "입력, 실행 코드와 데이터 해설", GH + "/blob/main/docs/transient-rz.md"
            ),
        ]
    )
    if audit.is_dir():
        story.extend(peak_recheck(audit))
        story.extend(experimental_recheck(audit))
    target.parent.mkdir(parents=True, exist_ok=True)
    doc = SimpleDocTemplate(
        str(target),
        pagesize=A4,
        topMargin=54,
        bottomMargin=53,
        leftMargin=42,
        rightMargin=42,
        title="EBR-II 사고 중 노심 국부 발열 및 온도",
    )
    doc.build(story, onFirstPage=footer, onLaterPages=footer)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=ROOT / "results/transient-rz")
    parser.add_argument(
        "--output",
        type=Path,
        default=ROOT / "output/pdf/EBR-II_Transient_RZ_Sensitivity.pdf",
    )
    args = parser.parse_args()
    build(args.results, args.output)
