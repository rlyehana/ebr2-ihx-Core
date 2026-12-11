"""1차 펌프 #1, #2와 보조 EM 펌프 (팀원 코드를 계통 규약에 맞춰 감싼 파일).

팀원 원본: components/pump/팀원_원본/pump.py (펌프/pump.pdf를 그대로 옮김, 고치지 않음)
  - pump_head(s, w): 사양서 식 3.1~3.7 NATDEMO 상사(homologous) 수두 곡선, 한 대 기준 [Pa]
  - em_pump_dp(I):   보조 EM 펌프 양정, 1.72 kPa x (I / 9000 A)^n, n = 1
  - pump_power(s, w, rho): 축동력 (정격 토크 x s^3)

이 파일이 더하는 것
  1. 회전수 경계조건: 경계조건_CSV/bc_pump_speed_<test>.csv (사양서 표 3.1.4.1.1, 3.2.4.1.1)
  2. 초기 운전점 맞춤 (speed_scale): 펌프 #2는 CSV 초기 회전수 764.9 rpm으로 식 3.1을 계산하면
     232.8 kg/s에서 269.4 kPa이다. 실측 토출압 288.9 kPa보다 7 % 낮고, 펌프 #1(799.0 rpm, 299.9 kPa)과
     같은 플레넘으로 토출하므로 정상운전이 성립하지 않는다. 그래서 펌프마다 회전수 곡선의 모양(초기 대비 비율)은
     CSV대로 두고, 크기만 t = 0 운전점을 만족하도록 맞춘다 (loop_momentum.calibrate가 정함).
     펌프 #1은 1.000, 펌프 #2는 약 1.04가 된다.
  3. 펌프 축동력 발열 (선택, 기본 끔): 팀원 계산으로 정격 근처 두 대 약 0.2 MW, 회전수 세제곱으로 줄어든다.
     사양서 출력 57.29 MW와 저온풀 온도는 이미 이 발열을 포함한 실측 열수지라서 기본은 끈다.

  4. 수두 곡선 영역 경계(s = 0.55 w)의 불연속을 +-10 % 폭에서 선형으로 섞는다 (smooth_head, 수치 처리).

온도: 펌프는 체적이 작아 들어온 온도를 그대로 내보낸다 (발열을 켜면 그만큼 올린다).
유량: 펌프가 아니라 loop_momentum이 정한다. 펌프는 회전수와 유량을 받아 수두를 준다.
"""

import os
from typing import Callable, Dict

from components.common import BC_DIR, cp_na, interp_linear, read_csv_columns, rho_na
from components.pump.팀원_원본 import pump as tm   # 팀원 원본 함수

H_R_PA = tm.H_R
W_R_KGS = tm.W_R
S_R_RPM = tm.S_R


def _speed_table(test: str, pump_id: int) -> Callable[[float], float]:
    cols = read_csv_columns(os.path.join(BC_DIR, f"bc_pump_speed_{test}.csv"))
    ts, rpm = cols["time_s"], cols[f"pump{pump_id}_rpm"]
    return lambda t: max(interp_linear(t, ts, rpm), 0.0)   # 음수 rpm(-1 수준)은 잡음 -> 0 (팀원 원본과 같음)


def _em_current_table(test: str) -> Callable[[float], float]:
    if test != "SHRT45R":
        return lambda t: 0.0                          # SHRT-17은 EM 펌프 전원 차단 (사양서 표 3.1.1.1)
    cols = read_csv_columns(os.path.join(BC_DIR, "bc_em_pump_current_SHRT45R.csv"))
    ts, amp = cols["time_s"], cols["current_A"]
    return lambda t: interp_linear(t, ts, amp)


def smooth_head(s_rpm: float, w: float, blend: float = 0.1) -> float:
    """팀원 pump_head와 같되, 회전 영역(b3m)과 정지 회전자 영역(b3t, b3l)의 경계 s = 0.55 w 근처
    +-blend(상대 폭) 안에서 두 식을 선형으로 섞는다.
    식 3.5의 경계에서 수두가 끊어져(SHRT-17 약 45 s, 펌프 #2에서 약 0.7 kPa) 운동량식의 해가 없어지는 것을 막는
    수치 처리다. 경계 밖에서는 팀원 함수 값과 똑같다. blend = 0이면 원본 그대로."""
    s = max(s_rpm, 0.0) / tm.S_R
    wb = w / tm.W_R
    if blend <= 0.0 or wb <= 0.0 or s <= 0.0:
        return tm.pump_head(s_rpm, w)
    r = s / (tm.EPS_M * wb)
    if r >= 1.0 + blend or r <= 1.0 - blend:
        return tm.pump_head(s_rpm, w)
    b3s, b4s = (tm.B3T, tm.B4T) if wb >= tm.W_T else (tm.B3L, tm.B4L)
    base = tm.B1 * s ** 2 + tm.B2 * s * wb
    h_turn = base + tm.B3M * wb ** tm.B4T
    h_stop = base + b3s * wb ** b4s
    x = (r - (1.0 - blend)) / (2.0 * blend)
    return (x * h_turn + (1.0 - x) * h_stop) * tm.H_R


class PrimaryPumps:
    name = "1차 펌프 #1, #2 + 보조 EM 펌프"
    status = "완료: 팀원 수두 모델(식 3.1) + 회전수 CSV, 유량은 루프 운동량이 계산"

    def __init__(self, test: str = "SHRT17", shaft_heat: bool = False, blend: float = 0.1) -> None:
        self.test = test
        self.blend = blend
        self._rpm = {1: _speed_table(test, 1), 2: _speed_table(test, 2)}
        self._em_A = _em_current_table(test)
        self.speed_scale = {1: 1.0, 2: 1.0}
        self.shaft_heat = shaft_heat
        self.w = {1: 0.0, 2: 0.0}          # 펌프별 유량 [kg/s] (루프 운동량이 넣어줌)
        self.t = 0.0
        self.last_Q_shaft_W = 0.0

    # ---- 루프 운동량이 쓰는 함수 ----------------------------------------------------------
    def speed_rpm(self, t_s: float, pump_id: int) -> float:
        return self.speed_scale[pump_id] * self._rpm[pump_id](t_s)

    def csv_speed_rpm(self, t_s: float, pump_id: int) -> float:
        return self._rpm[pump_id](t_s)

    def head_Pa(self, t_s: float, pump_id: int, w_kg_s: float) -> float:
        """펌프 한 대의 압력 상승 [Pa]. 회전자가 멈추면 음수(저항)가 된다 (식 3.5, 3.6)."""
        return smooth_head(self.speed_rpm(t_s, pump_id), w_kg_s, self.blend)

    def em_dp_Pa(self, t_s: float) -> float:
        """보조 EM 펌프 양정 [Pa]. Z-pipe S4 구간에서 유동 방향으로 더해진다."""
        return tm.em_pump_dp(self._em_A(t_s))

    def em_current_A(self, t_s: float) -> float:
        return self._em_A(t_s)

    def shaft_power_W(self, t_s: float, T_K: float) -> float:
        rho = rho_na(T_K)
        return sum(tm.pump_power(self.speed_rpm(t_s, i), self.w[i], rho)[1] for i in (1, 2))

    # ---- 계통 공통 규약 ----------------------------------------------------------------
    def _outlet(self, T_in_K: float, mdot_kg_s: float, t_s: float) -> float:
        self.t = t_s
        if not self.shaft_heat or mdot_kg_s <= 0.0:
            self.last_Q_shaft_W = 0.0
            return T_in_K
        Q = self.shaft_power_W(t_s, T_in_K)
        self.last_Q_shaft_W = Q
        return T_in_K + Q / (mdot_kg_s * cp_na(T_in_K))

    def init_steady(self, T_in_K: float, mdot_kg_s: float, t_s: float = 0.0) -> float:
        return self._outlet(T_in_K, mdot_kg_s, t_s)

    def step(self, dt_s: float, T_in_K: float, mdot_kg_s: float, t_s: float) -> float:
        return self._outlet(T_in_K, mdot_kg_s, t_s)

    def hydraulics(self, mdot_kg_s: float) -> Dict[str, float]:
        return {"dp_pump1_Pa": self.head_Pa(self.t, 1, self.w[1]),
                "dp_pump2_Pa": self.head_Pa(self.t, 2, self.w[2]),
                "dp_em_Pa": self.em_dp_Pa(self.t)}


# 예전 이름으로 부르던 곳을 위해 남긴다
Pump = PrimaryPumps
