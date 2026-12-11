"""상부 플레넘 (출구 플레넘): 사양서 형상의 두 구역 혼합 모델.

형상 (사양서 5.2.4절, 그림 5.2.4.1, 높이는 활성 노심 바닥 기준)
  - 구역 A, 노심 바로 위 원통: 1.182 ~ 1.655 m (높이 0.473 m), 지름 1.727 m
  - 구역 B, A를 둘러싼 고리:   0.814 ~ 1.655 m (높이 0.841 m), 지름 1.727 ~ 2.311 m
  - 출구: 구역 B 옆면의 Z-pipe 입구 (1.182 m)
  본문에는 "diameter 86.36 cm, 115.57 cm"로 적혀 있지만, 그림 치수(1.727, 2.311 m)와 차폐체 반지름
  1.797 m(그림 3.594 m)로 보아 본문 값은 반지름이다. 그림 값을 쓴다 (부피 1.108 + 1.559 = 2.667 m3).

모델: 노심 출구 소듐이 A로 들어가 섞이고, A에서 B로 넘어가 섞인 뒤 Z-pipe로 나간다 (완전 혼합 탱크 2개 직렬).
    rho V_A cp dT_A/dt = m cp (T_in - T_A)
    rho V_B cp dT_B/dt = m cp (T_A - T_B) + h A_w (T_w - T_B)      (벽은 선택)
  사양서는 배플판 정보가 없어 "Z-pipe 입구에서는 완전 혼합"을 권한다. 체적을 두는 이유는 ANL이 지적한 대로
  체적 없는(0차원) 모델이 Z-pipe 입구 온도를 너무 빨리 올리기 때문이다 (Sumner & Moisseytsev 2015, 5.2절).
  열성층(뜨거운 소듐이 위로 뜨는 것)은 다루지 않는다.

  선택: 벽 열용량. 플레넘 벽(스테인리스 2.54 cm 가정, 면적은 두 구역 겉면)과 소듐 사이 열전달계수 h.
  ANL은 SHRT-45R에서 h를 50 → 700 W/m2K로 올려 맞췄다. 기본은 끔.

수력: 활성 노심 위(0.3429 m)부터 집합체 출구(1.182 m)까지는 집합체 안이므로 노심 출구 온도의 기둥으로 본다.
  플레넘 안은 들어오는 높이와 나가는 높이가 같아(1.182 m) 중력 수두가 없다.

출력: T_A (노심 바로 위, 실측 "core outlet"과 비교), 반환값 T_B (Z-pipe 입구).
"""

import math
from typing import Dict

from components.common import cp_na, rho_na
from components.ihx.ihx import cp_ss304, rho_ss304

G = 9.80665
Z_FUEL_TOP_M = 0.3429     # 활성 노심 위
Z_OUTLET_M = 1.182        # 집합체 출구 = 구역 A 바닥 = Z-pipe 입구 높이
Z_TOP_M = 1.655
Z_B_BOTTOM_M = 0.814
D_A_M = 1.727
D_B_M = 2.311
V_A_M3 = math.pi / 4.0 * D_A_M ** 2 * (Z_TOP_M - Z_OUTLET_M)
V_B_M3 = math.pi / 4.0 * (D_B_M ** 2 - D_A_M ** 2) * (Z_TOP_M - Z_B_BOTTOM_M)
WALL_THICK_M = 0.0254     # 벽 열용량 선택 시 가정 두께
# 겉면: A 천장 + B 천장과 바닥 + B 바깥 옆면 (A 옆면은 A-B 경계, A 바닥은 집합체 머리)
A_WALL_M2 = (math.pi / 4.0 * D_A_M ** 2 + math.pi / 4.0 * (D_B_M ** 2 - D_A_M ** 2) * 2.0
             + math.pi * D_B_M * (Z_TOP_M - Z_B_BOTTOM_M))


class UpperPlenum:
    name = "상부 플레넘"

    def __init__(self, mode: str = "two_zone", volume_scale: float = 1.0, wall_h_W_m2K: float = 0.0) -> None:
        if mode not in ("two_zone", "one_zone", "none"):
            raise ValueError("mode는 two_zone, one_zone, none")
        self.mode = mode
        self.vs = volume_scale
        self.h_w = wall_h_W_m2K
        self.status = {"two_zone": "완료: 사양서 형상 두 구역 혼합 (2.67 m3)",
                       "one_zone": "비교용: 한 구역 혼합", "none": "비교용: 체적 없음 (예전)"}[mode]
        self.T_in = self.T_A = self.T = self.T_w = 720.0
        self.Q_wall_W = 0.0

    @property
    def volumes(self):
        if self.mode == "two_zone":
            return V_A_M3 * self.vs, V_B_M3 * self.vs
        if self.mode == "one_zone":
            return 0.0, (V_A_M3 + V_B_M3) * self.vs
        return 0.0, 0.0

    def init_steady(self, T_in_K: float, mdot_kg_s: float, t_s: float = 0.0) -> float:
        self.T_in = self.T_A = self.T = self.T_w = T_in_K
        self.Q_wall_W = 0.0
        return T_in_K

    @staticmethod
    def _mix(T_old: float, V: float, dt: float, m: float, T_up: float) -> float:
        if V <= 0.0:
            return T_up
        C = rho_na(T_old) * V / dt            # 질량/시간간격 [kg/s]
        return (C * T_old + m * T_up) / (C + m)

    def step(self, dt_s: float, T_in_K: float, mdot_kg_s: float, t_s: float) -> float:
        if mdot_kg_s < 0.0:
            raise ValueError("상부 플레넘 역류는 지원하지 않음")
        m = mdot_kg_s
        VA, VB = self.volumes
        self.T_in = T_in_K
        self.T_A = self._mix(self.T_A, VA, dt_s, m, T_in_K)
        if self.h_w > 0.0 and VB > 0.0:
            # B와 벽을 함께 후방 오일러로 푼다
            cp = cp_na(self.T)
            CB = rho_na(self.T) * VB * cp / dt_s
            Cw = rho_ss304(self.T_w) * cp_ss304(self.T_w) * A_WALL_M2 * WALL_THICK_M / dt_s
            g = self.h_w * A_WALL_M2
            a11, a12, b1 = CB + m * cp + g, -g, CB * self.T + m * cp * self.T_A
            a21, a22, b2 = -g, Cw + g, Cw * self.T_w
            det = a11 * a22 - a12 * a21
            TB = (b1 * a22 - a12 * b2) / det
            Tw = (a11 * b2 - a21 * b1) / det
            self.Q_wall_W = g * (TB - Tw)
            self.T, self.T_w = TB, Tw
        else:
            self.T = self._mix(self.T, VB, dt_s, m, self.T_A)
            self.T_w = self.T
        if self.mode != "two_zone":
            self.T_A = self.T
        return self.T

    def stored_energy_J(self, T_ref: float = 600.0) -> float:
        VA, VB = self.volumes
        e = sum(rho_na(T) * V * cp_na(T) * (T - T_ref) for T, V in ((self.T_A, VA), (self.T, VB)))
        if self.h_w > 0.0:
            e += rho_ss304(self.T_w) * cp_ss304(self.T_w) * A_WALL_M2 * WALL_THICK_M * (self.T_w - T_ref)
        return e

    def residence_time_s(self, mdot_kg_s: float) -> float:
        VA, VB = self.volumes
        return (rho_na(self.T_A) * VA + rho_na(self.T) * VB) / max(mdot_kg_s, 1e-9)

    def hydraulics(self, mdot_kg_s: float) -> Dict[str, float]:
        """집합체 안 0.3429 → 1.182 m 기둥 (노심 출구 온도). 플레넘 안은 들어오고 나가는 높이가 같다."""
        dz = Z_OUTLET_M - Z_FUEL_TOP_M
        return {"dp_grav_Pa": rho_na(self.T_in) * G * dz, "dz_m": dz}


# ---- 자체 검산 ------------------------------------------------------------------------------
def _run_self_checks() -> None:
    ok = True

    def check(name, cond, detail=""):
        nonlocal ok
        ok &= bool(cond)
        print(f"  [{'통과' if cond else '실패'}] {name}: {detail}")

    print("상부 플레넘 검산")
    check("부피 (그림 치수)", abs(V_A_M3 - 1.108) < 0.002 and abs(V_B_M3 - 1.559) < 0.002,
          f"A {V_A_M3:.3f} + B {V_B_M3:.3f} = {V_A_M3 + V_B_M3:.3f} m3")
    up = UpperPlenum()
    up.init_steady(723.0, 455.0)
    T = [up.step(0.1, 723.0, 455.0, 0.1 * i) for i in range(50)]
    check("정상상태 유지", max(abs(x - 723.0) for x in T) < 1e-9, "입구 = 출구 = 723 K")
    # 계단 응답: 탱크 2개 직렬의 해석해 (작은 계단이라 밀도 거의 일정)
    up.init_steady(700.0, 50.0)
    dt, t_end = 0.01, 60.0
    for i in range(int(t_end / dt)):
        up.step(dt, 701.0, 50.0, dt * (i + 1))
    rho = rho_na(700.5)
    tA, tB = rho * V_A_M3 / 50.0, rho * V_B_M3 / 50.0
    exact = 1.0 - (tA * math.exp(-t_end / tA) - tB * math.exp(-t_end / tB)) / (tA - tB)
    check("1 K 계단 응답 vs 해석해 (탱크 2개 직렬)", abs((up.T - 700.0) - exact) < 2e-3,
          f"t = 60 s 계산 {up.T - 700.0:.4f} K, 해석해 {exact:.4f} K (tA {tA:.1f} s, tB {tB:.1f} s)")
    for h in (0.0, 700.0):
        # 저장 에너지는 시작 온도의 물성으로 고정해 센다 (모델도 한 스텝 안에서는 직전 물성을 쓴다)
        up = UpperPlenum(wall_h_W_m2K=h)
        up.init_steady(700.0, 30.0)
        VA, VB = up.volumes
        cna = rho_na(700.0) * cp_na(700.0)
        cw = rho_ss304(700.0) * cp_ss304(700.0) * A_WALL_M2 * WALL_THICK_M if h > 0 else 0.0
        E = lambda u: cna * (VA * u.T_A + VB * u.T) + cw * u.T_w   # noqa: E731
        E0, net, dt = E(up), 0.0, 0.5
        for i in range(400):
            Tin = 700.0 + 5.0 * math.sin(i * dt / 40.0)
            Tout = up.step(dt, Tin, 30.0, (i + 1) * dt)
            net += 30.0 * dt * cp_na(700.0) * (Tin - Tout)
        dE = E(up) - E0
        check(f"에너지 보존 (벽 h = {h:.0f} W/m2K)", abs(dE - net) / max(abs(net), 1.0) < 0.01,
              f"저장 변화 {dE/1e6:.4f} MJ, 순유입 {net/1e6:.4f} MJ")
    up = UpperPlenum(mode="none")
    up.init_steady(700.0, 10.0)
    check("체적 없음 모드 = 입구 그대로", up.step(0.1, 750.0, 10.0, 0.1) == 750.0, "")
    check("역류 막음", _raises(lambda: UpperPlenum().step(0.1, 700.0, -1.0, 0.1)), "ValueError")
    print("모두 통과" if ok else "실패 있음")
    if not ok:
        raise SystemExit(1)


def _raises(fn) -> bool:
    try:
        fn()
    except ValueError:
        return True
    return False


if __name__ == "__main__":
    _run_self_checks()
