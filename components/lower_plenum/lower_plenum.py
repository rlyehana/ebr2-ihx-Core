"""하부 플레넘 (입구 플레넘): 고압, 저압 플레넘 두 개를 나란히 둔 혼합 모델.

펌프 토출 소듐은 고압 배관(노심 1~7열, 유량 약 85 %)과 저압 배관(8~16열 블랭킷, 약 15 %)으로 나뉘어
각 입구 플레넘에서 섞인 뒤 노심으로 들어간다 (사양서 2장, 5.2.3절).

    rho V_HP cp dT_HP/dt = f_HP m cp (T_in - T_HP)
    rho V_LP cp dT_LP/dt = (1 - f_HP) m cp (T_in - T_LP)
    노심 입구 온도 = f_HP T_HP + (1 - f_HP) T_LP      (노심은 아직 한 채널이라 섞어서 넘긴다)

부피는 사양서 그림 5.2.3.2에서 읽은 대략값이다 (그림이 축척이 아니고 내부 구조가 복잡해 ±30 % 정도로 본다).
  - 고압: 안지름 1.767 m, 유체 높이 약 0.36 m (전체 0.483 m − 위 격자판 0.096 m − 칸막이 약 0.03 m),
          그 안을 지나는 블랭킷 공급관 510개(바깥지름 4.902 cm)를 뺌 → 약 0.54 m3
  - 저압: 안지름 1.765 m, 유체 높이 약 0.336 m (전체 0.445 m − 아래 격자판 0.096 m − 수평 배플 0.0127 m),
          가운데 막힌 원통(지름 0.610 m)을 뺌 → 약 0.72 m3
  두 플레넘의 출력 온도(고압, 저압 입구 플레넘 온도)는 벤치마크가 계산을 요구하는 값이다 (사양서 6장).

빠진 것: 펌프 → 플레넘 배관의 수송 지연(고압 배관 2 × 0.60 m3)과 배관-저온풀 열교환
(ANL은 성층된 저온풀과의 열교환이 저압 플레넘 온도를 몇 K 떨어뜨렸다고 봤다).
수력: 플레넘 안 압력손실은 루프 운동량의 "나머지 손실" 계수에 들어 있다.
"""

import math
from typing import Dict

from components.common import cp_na, rho_na

HP_FLOW_FRACTION = 0.85
H_HP_M = 0.483 - 0.096 - 0.03
H_LP_M = 0.445 - 0.096 - 0.0127
V_HP_M3 = math.pi / 4.0 * 1.767 ** 2 * H_HP_M - 510 * math.pi / 4.0 * 0.04902 ** 2 * H_HP_M
V_LP_M3 = math.pi / 4.0 * (1.765 ** 2 - 0.610 ** 2) * H_LP_M


class LowerPlenum:
    name = "하부 플레넘"

    def __init__(self, volume_scale: float = 1.0, hp_fraction: float = HP_FLOW_FRACTION) -> None:
        self.vs = volume_scale
        self.f = hp_fraction
        self.status = ("완료: 고압/저압 플레넘 혼합 (부피는 그림에서 읽은 대략값)" if volume_scale > 0
                       else "비교용: 체적 없음 (예전)")
        self.T_HP = self.T_LP = self.T = 625.0

    def init_steady(self, T_in_K: float, mdot_kg_s: float, t_s: float = 0.0) -> float:
        self.T_HP = self.T_LP = self.T = T_in_K
        return T_in_K

    @staticmethod
    def _mix(T_old: float, V: float, dt: float, m: float, T_up: float) -> float:
        if V <= 0.0:
            return T_up
        C = rho_na(T_old) * V / dt
        return (C * T_old + m * T_up) / (C + m)

    def step(self, dt_s: float, T_in_K: float, mdot_kg_s: float, t_s: float) -> float:
        if mdot_kg_s < 0.0:
            raise ValueError("하부 플레넘 역류는 지원하지 않음")
        m = mdot_kg_s
        self.T_HP = self._mix(self.T_HP, V_HP_M3 * self.vs, dt_s, self.f * m, T_in_K)
        self.T_LP = self._mix(self.T_LP, V_LP_M3 * self.vs, dt_s, (1.0 - self.f) * m, T_in_K)
        self.T = self.f * self.T_HP + (1.0 - self.f) * self.T_LP
        return self.T

    def residence_time_s(self, mdot_kg_s: float) -> Dict[str, float]:
        m = max(mdot_kg_s, 1e-9)
        return {"HP": rho_na(self.T_HP) * V_HP_M3 * self.vs / (self.f * m),
                "LP": rho_na(self.T_LP) * V_LP_M3 * self.vs / ((1.0 - self.f) * m)}


def _run_self_checks() -> None:
    ok = True

    def check(name, cond, detail=""):
        nonlocal ok
        ok &= bool(cond)
        print(f"  [{'통과' if cond else '실패'}] {name}: {detail}")

    print("하부 플레넘 검산")
    check("부피", 0.4 < V_HP_M3 < 0.7 and 0.6 < V_LP_M3 < 0.85, f"고압 {V_HP_M3:.3f}, 저압 {V_LP_M3:.3f} m3")
    lp = LowerPlenum()
    lp.init_steady(625.0, 465.0)
    T = [lp.step(0.1, 625.0, 465.0, 0.1 * i) for i in range(50)]
    check("정상상태 유지", max(abs(x - 625.0) for x in T) < 1e-9, "")
    lp.init_steady(625.0, 12.0)
    dt, t_end = 0.01, 40.0
    for i in range(int(t_end / dt)):
        lp.step(dt, 626.0, 12.0, dt * (i + 1))
    rho = rho_na(625.5)
    tH, tL = rho * V_HP_M3 / (0.85 * 12.0), rho * V_LP_M3 / (0.15 * 12.0)
    ex = 0.85 * (1 - math.exp(-t_end / tH)) + 0.15 * (1 - math.exp(-t_end / tL))
    check("1 K 계단 응답 vs 해석해", abs((lp.T - 625.0) - ex) < 2e-3,
          f"t = 40 s 계산 {lp.T - 625.0:.4f} K, 해석해 {ex:.4f} K (고압 {tH:.0f} s, 저압 {tL:.0f} s, 유량 12 kg/s)")
    cna = rho_na(625.0) * cp_na(625.0)
    lp.init_steady(625.0, 20.0)
    E = lambda u: cna * (V_HP_M3 * u.T_HP + V_LP_M3 * u.T_LP)   # noqa: E731
    E0, net, dt = E(lp), 0.0, 0.5
    for i in range(400):
        Tin = 625.0 + 3.0 * math.sin(i * dt / 30.0)
        lp.step(dt, Tin, 20.0, (i + 1) * dt)
        net += dt * cp_na(625.0) * (20.0 * Tin - 0.85 * 20.0 * lp.T_HP - 0.15 * 20.0 * lp.T_LP)
    dE = E(lp) - E0
    check("에너지 보존", abs(dE - net) / max(abs(net), 1.0) < 0.01, f"저장 변화 {dE/1e6:.4f} MJ, 순유입 {net/1e6:.4f} MJ")
    check("체적 0 = 입구 그대로", LowerPlenum(volume_scale=0.0).step(0.1, 630.0, 10.0, 0.1) == 630.0, "")
    print("모두 통과" if ok else "실패 있음")
    if not ok:
        raise SystemExit(1)


if __name__ == "__main__":
    _run_self_checks()
