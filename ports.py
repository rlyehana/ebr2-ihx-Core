"""네 단계의 CSV 경계 규약. 물성은 공통 소듐 온도식으로 산출한다."""

import argparse
import csv
import math
import os
from pathlib import Path

from components.common import CORE_INLET_F, FLOW_GPM, f_to_k, gpm_to_kgs
from components.ihx.ihx import cp_na, k_na, mu_na, rho_na

ROOT = Path(__file__).resolve().parent
INPUT = ROOT / "inputs"
NAMES = ("pressure", "01_pumps", "02_reactor", "03_em_zpipe", "04_ihx")
G = 9.80665
PSI = 6894.757293
CASES = ("NORMAL", *FLOW_GPM)


class Case:
    def __init__(self, test):
        if test not in CASES:
            raise ValueError(test)
        self.test = test
        # 정상 기준에는 17의 초기 열수력 조건만 사용한다. 시간축은 유지한다.
        self.boundary = test = "SHRT17" if test == "NORMAL" else test
        self.pool = 624.71 if test == "SHRT17" else f_to_k(CORE_INLET_F[test])
        self.rho0 = rho_na(self.pool)
        # 기존 망의 초기 분기와 우회비. 45R은 해당 시험의 총유량과 누설비를 사용한다.
        if test == "SHRT17":
            self.total, self.lower, self.hot, self.z, self.hx = (
                466.03,
                464.94,
                455.36,
                452.07,
                451.12,
            )
        else:
            self.total, self.lower, self.hot, self.z, self.hx = [
                gpm_to_kgs(FLOW_GPM[test][k])
                for k in (
                    "pump_total",
                    "lower_plenum",
                    "core_outlet",
                    "ihx_inlet",
                    "ihx_outlet",
                )
            ]
        self.h0 = self.lower * 399.68 / 464.94
        self.l0 = self.lower - self.h0
        self.bypass = 3.76 / 399.68
        self.active = (self.hot - self.l0) / self.h0 - self.bypass
        self.pump_ratio = self.total / self.lower
        self.z_ratio = self.z / self.hot
        self.hx_ratio = self.hx / self.z
        self.pout0 = 6.36 * PSI * (self.hot / 455.36) ** 2
        self.start = [self.h0 / 2, self.l0 / 2] * 2

    def bc_time(self, t):
        return 0.0 if self.test == "NORMAL" else t

    def hot_flow(self, h, l):
        return (self.active + self.bypass) * h + l


def props(T):
    if not 400 < T < 1200:
        raise ValueError(f"공통 물성 범위 밖 {T} K")
    return {
        "T_K": T,
        "T_C": T - 273.15,
        "rho_kg_m3": rho_na(T),
        "cp_J_kgK": cp_na(T),
        "mu_Pa_s": mu_na(T),
        "k_W_mK": k_na(T),
    }


def port(c, t, num, T, m, p, **details):
    if m <= 0:
        raise ValueError(f"{t} s 합산 역류는 지원하지 않습니다")
    row = dict(
        test=c.test,
        stage=num,
        time_s=t,
        pool_K=c.pool,
        mdot_kg_s=m,
        **props(T),
        p_star_Pa=p,
        **details,
    )
    if not all(math.isfinite(x) for x in list(row.values())[1:]):
        raise ArithmeticError("비유한 출력")
    return row


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def save(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, path)


def process(stage, c, path, output, detail=None):
    previous = None
    results = []
    nodes = []
    for raw in read(path):
        if raw["test"] != c.test or int(raw["stage"]) != stage.number - 1:
            raise ValueError("시험명 또는 직전 구간 번호 불일치")
        r = {k: float(v) for k, v in raw.items() if k != "test"}
        t = r["time_s"]
        dt = t - previous if previous is not None else 0
        if (
            (previous is None and t != 0)
            or (previous is not None and dt <= 0)
            or not all(map(math.isfinite, r.values()))
        ):
            raise ValueError("0 s에서 시작하는 유한한 오름차순 시계열 필요")
        if abs(r["pool_K"] - c.pool) > 1e-7:
            raise ValueError("고정 풀 온도 불일치")
        if stage.number > 1 and (
            r["mdot_kg_s"] <= 0
            or any(
                not math.isclose(r[k], v, rel_tol=1e-7)
                for k, v in props(r["T_K"]).items()
            )
        ):
            raise ValueError(f"{t} s 경계 물성 또는 유량 오류")
        results.append(stage.step(r, dt))
        if detail and t in (0, 30, 60, 90, 120, 180, 300, 600, 900):
            nodes.extend(stage.nodes(t))
        previous = t
    if not results:
        raise ValueError("경계 행 없음")
    save(output, results)
    if nodes:
        save(detail, nodes)
    print(
        f"{output.name} | {len(results)} rows | {previous:g} s | {results[-1]['T_K']:.3f} K | {results[-1]['mdot_kg_s']:.4f} kg/s"
    )


def cli(cls):
    ap = argparse.ArgumentParser(description=cls.__doc__)
    ap.add_argument("--test", choices=CASES, default="SHRT17")
    ap.add_argument("--input", type=Path)
    ap.add_argument("--output", type=Path)
    a = ap.parse_args()
    n = cls.number
    folder = ROOT / "results" / a.test
    src = a.input or (
        INPUT / f"pressure_{a.test}.csv" if n == 1 else folder / (NAMES[n - 1] + ".csv")
    )
    out = a.output or folder / (NAMES[n] + ".csv")
    if src.resolve() == out.resolve():
        raise ValueError("입출력 경로가 같습니다")
    c = Case(a.test)
    process(
        cls(c), c, src, out, out.with_name(out.stem + "_nodes.csv") if n == 2 else None
    )
