"""계통 공통 규약: 단위, 나트륨 물성, 유량 분배표, 경계조건 CSV 읽기.

모든 부품은 이 파일의 물성과 변환을 써서 같은 숫자로 계산한다 (연동_규약.md 참고).
- 단위: SI (K, kg/s, Pa, m, W, s)
- 나트륨 물성: components/ihx/ihx.py의 SAS4A/SASSYS-1 온도식을 그대로 가져다 쓴다 (한 곳에서만 관리)
"""

import csv
import os
from typing import Callable, Dict, List, Tuple

from components.ihx.ihx import cp_na, interp_linear, rho_na  # noqa: F401  (다른 부품이 여기서 가져다 씀)

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BC_DIR = os.path.join(REPO_ROOT, "경계조건_CSV")

GPM_TO_M3S = 6.30901964e-5


def f_to_k(temp_f: float) -> float:
    return (temp_f - 32.0) * 5.0 / 9.0 + 273.15


def k_to_c(temp_k: float) -> float:
    return temp_k - 273.15


# 사양서 유량은 800 °F 기준 체적유량(gpm)이라 같은 온도의 밀도로 질량유량을 만든다
RHO_800F = rho_na(f_to_k(800.0))  # 849.13 kg/m^3


def gpm_to_kgs(gpm: float) -> float:
    return gpm * GPM_TO_M3S * RHO_800F


# 사양서 표 5.3.1.1 (p.129), SHRT-17 초기 위치별 유량 [gpm]. 차이는 누설이다.
FLOW_GPM_SHRT17: Dict[str, float] = {
    "pump_total": 8699.1,     # 1차 펌프 두 대 출구 합
    "lower_plenum": 8678.6,   # 하부 플레넘 입구
    "core_outlet": 8500.0,    # 노심 출구
    "ihx_inlet": 8438.5,      # Z-pipe 유량: 노심 출구 - 원자로 덮개 누설 61.5 (§5.3.1). IHX 입구 누설 17.6은 Z-pipe 뒤
    "ihx_outlet": 8421.0,     # IHX 출구 = 튜브 번들 유량으로 사용
}

# 사양서 표 5.3.2.1 (p.130), SHRT-45R 초기 위치별 유량 [gpm]. 비율은 SHRT-17과 같다 (사양서가 같은 누설 비율로 맞춤)
FLOW_GPM_SHRT45R: Dict[str, float] = {
    "pump_total": 8971.9,
    "lower_plenum": 8950.8,
    "core_outlet": 8766.6,
    "ihx_inlet": 8703.2,      # Z-pipe 입구 실측 (§5.3.2)
    "ihx_outlet": 8685.1,     # IHX 입구 누설 18.1 뺀 값
}
FLOW_GPM = {"SHRT17": FLOW_GPM_SHRT17, "SHRT45R": FLOW_GPM_SHRT45R}

# 펌프별 초기 유량 [gpm at 800 °F]: SHRT-17 표 5.3.1.1, SHRT-45R 표 5.3.2.1 (p.26)
PUMP_FLOW_GPM = {"SHRT17": {1: 4352.6, 2: 4346.5}, "SHRT45R": {1: 4489.1, 2: 4482.8}}

# 초기 노심 입구(= 저온풀) 온도 [°F]: 표 3.1.1.1 (p.9), 표 3.2.1.1 (p.24)
CORE_INLET_F = {"SHRT17": 664.8, "SHRT45R": 650.8}


def flow_fractions(table: Dict[str, float]) -> Dict[str, float]:
    """위치별 유량을 펌프 총유량 대비 비율로 바꾼다. 과도 중에도 이 비율을 유지한다고 가정한다."""
    total = table["pump_total"]
    return {k: v / total for k, v in table.items()}


def read_csv_columns(path: str) -> Dict[str, List[float]]:
    with open(path, encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    return {k: [float(r[k]) for r in rows] for k in rows[0]}


def power_schedule(test: str = "SHRT17") -> Callable[[float], float]:
    """출력 시간표 [W]. SHRT-17: 사양서 표 3.1.4.2.1 (p.19).
    SHRT-45R: 사양서는 점동특성으로 계산하라고 하지만 노심 코드가 아직 없으므로, ANL/NSE-22/11 그림 5.10의
    실측 총출력을 경계조건으로 쓴다 (ANL도 같은 방법으로 비교 계산을 함)."""
    cols = read_csv_columns(os.path.join(BC_DIR, f"bc_power_{test}.csv"))
    times, power = cols["time_s"], cols["total_W"]
    return lambda t: interp_linear(t, times, power)


def pump_speed_ratio(test: str = "SHRT17") -> Callable[[float], float]:
    """사양서 1차 펌프 회전수 (SHRT-17: 표 3.1.4.1.1, p.14), 두 대 평균의 초기 대비 비율."""
    cols = read_csv_columns(os.path.join(BC_DIR, f"bc_pump_speed_{test}.csv"))
    avg = [0.5 * (a + b) for a, b in zip(cols["pump1_rpm"], cols["pump2_rpm"])]
    ratio = [r / avg[0] for r in avg]
    times = cols["time_s"]
    return lambda t: interp_linear(t, times, ratio)


class PassThrough:
    """체적과 열손실이 없는 부품: 들어온 온도를 그대로 내보낸다 (임시 모델용 공통 틀)."""

    name = "pass-through"
    status = "임시"

    def init_steady(self, T_in_K: float, mdot_kg_s: float, t_s: float = 0.0) -> float:
        return T_in_K

    def step(self, dt_s: float, T_in_K: float, mdot_kg_s: float, t_s: float) -> float:
        return T_in_K

    def hydraulics(self, mdot_kg_s: float) -> Dict[str, float]:
        return {}


Inflow = Tuple[float, float]  # (질량유량 kg/s, 온도 K)
