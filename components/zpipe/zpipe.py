"""Z-pipe (원자로 출구 배관): 상부 플레넘 -> IHX 1차 입구.

무엇을 계산하나
  칸마다 두 개의 온도를 푼다.
    Tf: 흐르는 소듐
    Ts: 배관 구조물 (내관 벽 + 이중관 사이 정체 소듐 + 외관 벽을 한 덩어리로)
  흐르는 소듐 -> 구조물 -> 저온풀 순서로 열이 빠진다 (열저항 직렬).

    Cf dTf/dt = mdot cp (T_up - Tf) - (Tf - Ts)/R1
    Cs dTs/dt = (Tf - Ts)/R1 - (Ts - Tpool)/R2

  후방 오일러 + 상류차분. 상류 칸부터 2x2 식을 차례로 풀면 해가 바로 나온다.
  계수(h, 물성)는 직전 시각 온도로 정한다 (IHX와 같은 반암시적 방식).

형상 (ANL-ARC-226 Rev.1 §5.2.6, pp.118-121)
  - 직선 5개 0.446 / 1.182 / 2.737 / 1.572 / 1.712 m, 곡관 4개 90 / 135 / 135 / 69도, 곡률반경 0.533 m
  - 전체 길이 11.652 m, 입구 높이 1.182 m, 출구 높이 4.908 m (상승 3.726 m), 노심 바닥 기준
  - 이중관: 내관 14인치 Sch 10, 외관 18인치 Sch 10, 사이에 정체 소듐 (p.119)
  - 보조 EM 펌프는 1.572 m 구간(S4) 바깥에 붙어 있고 관 안쪽 형상은 같다 (p.30, p.119)
  - 칸 나누기(9/18/36)와 곡관 길이 정규화는 팀원 원본(팀원_원본/zpipe_nodalization.py)과 같다

이 파일에서 정한 것 (근거는 components/zpipe/README.md)
  - 관 규격: ASME B36.10 14" Sch10 (외경 355.6 mm, 두께 6.35 mm), 18" Sch10 (457.2 mm, 6.35 mm)
  - 높이: S1-B1-S2는 1.182 m 수평, B2-S3-B3에서 올라가고, S4-B4-S5는 4.908 m 수평.
    69도 굽힘과 1.712 m는 평면도(그림 5.2.6.2)에 나오는 수평 방향 꺾임이다.
    공칭 각도로 계산한 상승 3.761 m를 사양서 3.726 m에 맞춰 0.9 % 줄였다.
  - 안쪽 열전달: Seban-Shimazaki Nu = 5 + 0.025 Pe^0.8 (IHX 튜브측과 같은 식)
  - 정체 소듐 층: 순수 전도 (자연대류 무시 = 열손실 최소 쪽). ann_k_factor로 키울 수 있다
  - 바깥 열전달: 수평 원관 자연대류 Churchill-Chu (1975), 모든 Pr에 적용
  - 마찰: 층류 64/Re, 난류 Filonenko (매끈한 관), 곡관 Idelchik, 플레넘 출구 K = 0.5

부호와 단위: SI. 유량은 상부 플레넘 -> IHX 방향이 +. 역류는 아직 지원하지 않는다 (ValueError).
"""

import math
from typing import Dict, List, Tuple

from components.ihx.ihx import (cp_na, cp_ss304, k_na, k_ss304, mu_na, nusselt_tube, rho_na,
                                rho_ss304)

G = 9.81

# ---- 사양서 형상 (§5.2.6) --------------------------------------------------------------
LENGTH_M = 11.652
Z_IN_M = 1.182
Z_OUT_M = 4.908
BEND_RADIUS_M = 0.533
STRAIGHT_M = {"S1": 0.446, "S2": 1.182, "S3": 2.737, "S4": 1.572, "S5": 1.712}
BEND_DEG = {"B1": 90.0, "B2": 135.0, "B3": 135.0, "B4": 69.0}
ORDER = ["S1", "B1", "S2", "B2", "S3", "B3", "S4", "B4", "S5"]
EM_PUMP_REGION = "S4"

# ---- 관 규격 (ASME B36.10) -------------------------------------------------------------
INNER_OD_M, INNER_WALL_M = 0.3556, 0.00635   # 14" Sch 10
OUTER_OD_M, OUTER_WALL_M = 0.4572, 0.00635   # 18" Sch 10
D_FLOW_M = INNER_OD_M - 2.0 * INNER_WALL_M   # 0.3429 m
FLOW_AREA_M2 = 0.25 * math.pi * D_FLOW_M ** 2  # 0.09235 m2

K_PLENUM_EXIT = 0.5  # 상부 플레넘 -> 관 입구 (날카로운 모서리 입구)


def region_lengths() -> Dict[str, float]:
    """직선은 사양서 값, 곡관은 R*theta를 전체 11.652 m에 맞게 비례 조정 (팀원 원본과 같은 방법)."""
    arcs = {k: BEND_RADIUS_M * math.radians(v) for k, v in BEND_DEG.items()}
    target = LENGTH_M - sum(STRAIGHT_M.values())
    scale = target / sum(arcs.values())
    out = dict(STRAIGHT_M)
    out.update({k: a * scale for k, a in arcs.items()})
    return out


def _rise_nominal(region: str, frac: float, L: Dict[str, float]) -> float:
    """구간 시작부터 frac(0~1)만큼 갔을 때의 높이 증가 (보정 전)."""
    R = L["B2"] / math.radians(BEND_DEG["B2"])  # 정규화된 곡률반경
    a135 = math.radians(135.0)
    if region == "B2":   # 수평(+x)에서 위로 꺾여 135도 방향까지
        psi = frac * a135
        return R * (1.0 - math.cos(psi))
    if region == "S3":   # 45도 상승
        return frac * L["S3"] * math.sin(math.radians(45.0))
    if region == "B3":   # 135도 방향에서 다시 +x로, 계속 올라감
        psi = frac * a135
        return R * (math.cos(a135 - psi) - math.cos(a135))
    return 0.0


def elevation_at(s_m: float) -> float:
    """중심선 거리 s [m]에서의 높이 [m] (노심 바닥 기준)."""
    L = region_lengths()
    rises = {r: _rise_nominal(r, 1.0, L) for r in ("B2", "S3", "B3")}
    scale = (Z_OUT_M - Z_IN_M) / sum(rises.values())
    z, s0 = Z_IN_M, 0.0
    for r in ORDER:
        if s_m <= s0 + L[r] + 1e-12:
            return z + scale * _rise_nominal(r, max(0.0, (s_m - s0) / L[r]), L)
        z += scale * _rise_nominal(r, 1.0, L)
        s0 += L[r]
    return Z_OUT_M


def friction_factor(Re: float) -> float:
    """매끈한 원관 Darcy f. 층류 64/Re (Re<=2000), Filonenko (Re>=4000), 사이는 선형."""
    if Re <= 1e-12:
        return 0.0
    if Re <= 2000.0:
        return 64.0 / Re
    turb = lambda r: (1.82 * math.log10(r) - 1.64) ** -2  # noqa: E731
    if Re >= 4000.0:
        return turb(Re)
    w = (Re - 2000.0) / 2000.0
    return (1.0 - w) * 64.0 / 2000.0 + w * turb(4000.0)


def bend_k(theta_deg: float, r_over_d: float) -> float:
    """곡관 국부손실 (Idelchik, 매끈한 관): K = A1(theta) * B1(R/D), R/D >= 1."""
    B1 = 0.21 / math.sqrt(r_over_d)
    if theta_deg <= 70.0:
        A1 = 0.9 * math.sin(math.radians(theta_deg))
    elif theta_deg >= 100.0:
        A1 = 0.7 + 0.35 * theta_deg / 90.0
    else:
        A1 = 1.0
    return A1 * B1


def h_natural_cylinder(T_surf: float, T_pool: float, D: float) -> float:
    """수평 원관 바깥 자연대류 h [W/m2K]. Churchill-Chu (1975), 막온도 물성."""
    Tm = 0.5 * (T_surf + T_pool)
    dT = max(abs(T_surf - T_pool), 1e-3)
    rho, mu, k, cp = rho_na(Tm), mu_na(Tm), k_na(Tm), cp_na(Tm)
    beta = (0.21390 + 2.0 * 1.1046e-5 * Tm) / rho
    nu, alpha = mu / rho, k / (rho * cp)
    Ra = G * beta * dT * D ** 3 / (nu * alpha)
    Pr = nu / alpha
    Nu = (0.60 + 0.387 * Ra ** (1.0 / 6.0) / (1.0 + (0.559 / Pr) ** (9.0 / 16.0)) ** (8.0 / 27.0)) ** 2
    return Nu * k / D


class Cell:
    def __init__(self, region: str, s0: float, s1: float) -> None:
        self.region, self.s0, self.s1 = region, s0, s1
        self.L = s1 - s0
        self.z0, self.z1 = elevation_at(s0), elevation_at(s1)


class ZPipe:
    name = "Z-pipe"
    status = "완료: 이중관 열손실 + 구조물 열용량, 형상/마찰/곡관/중력"

    def __init__(self, parts_per_region: int = 2, heat_loss: bool = True, structure_heat_capacity: bool = True,
                 ann_k_factor: float = 1.0, h_out_W_m2K: float = None, k_plenum_exit: float = K_PLENUM_EXIT) -> None:
        if int(parts_per_region) != parts_per_region or parts_per_region < 1:
            raise ValueError("parts_per_region는 1 이상의 정수 (1/2/4/8 -> 9/18/36/72칸)")
        L = region_lengths()
        self.cells: List[Cell] = []
        s = 0.0
        for r in ORDER:
            for _ in range(parts_per_region):
                ds = L[r] / parts_per_region
                self.cells.append(Cell(r, s, s + ds))
                s += ds
        self.n = len(self.cells)
        self.heat_loss = heat_loss
        self.struct_cap = structure_heat_capacity
        self.ann_k_factor = ann_k_factor
        self.h_out_fixed = h_out_W_m2K
        self.k_exit = k_plenum_exit
        self.A = FLOW_AREA_M2
        self.T_ambient_K = 625.0   # 저온풀 온도. system.py가 매 스텝 넣어준다
        self.Tf = [700.0] * self.n
        self.Ts = [700.0] * self.n
        self.Q_to_pool_W = 0.0     # 이번 스텝에 저온풀로 나간 열 (저온풀 에너지식에 넣는다)
        self.T_ambient_cells = None   # 칸별 바깥(저온풀) 온도. 성층 저온풀이면 system.py가 칸 높이의 온도를 넣는다
        self.q_cells_W = [0.0] * self.n
        self.last_energy_residual_W = 0.0

    # ---- 열저항 (단위 길이당, m K / W) --------------------------------------------------
    def _resistances_per_m(self, Tf: float, Ts: float, mdot: float, Tp: float = None) -> Tuple[float, float, float]:
        """반환: (R1' 소듐->구조물 중심, R2' 구조물 중심->저온풀, h_in)."""
        r_ii, r_io = 0.5 * D_FLOW_M, 0.5 * INNER_OD_M
        r_oi, r_oo = 0.5 * OUTER_OD_M - OUTER_WALL_M, 0.5 * OUTER_OD_M
        Pe = abs(mdot) * D_FLOW_M / (self.A * k_na(Tf)) * cp_na(Tf)   # Pe = Re Pr = G D cp / k
        h_in = nusselt_tube(Pe, "seban") * k_na(Tf) / D_FLOW_M
        R_conv_in = 1.0 / (h_in * 2.0 * math.pi * r_ii)
        R_wall_in = math.log(r_io / r_ii) / (2.0 * math.pi * k_ss304(0.5 * (Tf + Ts)))
        R_ann = math.log(r_oi / r_io) / (2.0 * math.pi * k_na(Ts) * self.ann_k_factor)
        R_wall_out = math.log(r_oo / r_oi) / (2.0 * math.pi * k_ss304(Ts))
        Tp = self.T_ambient_K if Tp is None else Tp
        R_inner_part = R_ann / 2.0 + R_wall_out
        if self.h_out_fixed is not None:
            h_out = self.h_out_fixed
        else:  # 바깥 표면온도를 모르므로 몇 번 고쳐 쓴다
            h_out = 2000.0
            for _ in range(4):
                R_conv_out = 1.0 / (h_out * 2.0 * math.pi * r_oo)
                T_surf = Tp + (Ts - Tp) * R_conv_out / (R_inner_part + R_conv_out)
                h_out = h_natural_cylinder(T_surf, Tp, OUTER_OD_M)
        R_conv_out = 1.0 / (h_out * 2.0 * math.pi * r_oo)
        R1 = R_conv_in + R_wall_in + R_ann / 2.0
        R2 = R_inner_part + R_conv_out
        return R1, R2, h_in

    def _cap_struct_per_m(self, Ts: float) -> float:
        """구조물 열용량 [J/(m K)]: 내관 벽 + 정체 소듐 + 외관 벽."""
        A_in = 0.25 * math.pi * (INNER_OD_M ** 2 - D_FLOW_M ** 2)
        D_oi = OUTER_OD_M - 2.0 * OUTER_WALL_M
        A_ann = 0.25 * math.pi * (D_oi ** 2 - INNER_OD_M ** 2)
        A_out = 0.25 * math.pi * (OUTER_OD_M ** 2 - D_oi ** 2)
        ss = rho_ss304(Ts) * cp_ss304(Ts)
        return (A_in + A_out) * ss + A_ann * rho_na(Ts) * cp_na(Ts)

    # ---- 한 칸 풀기 --------------------------------------------------------------------
    def _solve(self, dt_s: float, T_in: float, mdot: float) -> float:
        if mdot < 0.0:
            raise ValueError("Z-pipe 역류는 아직 지원하지 않음 (상류 경계온도가 IHX 쪽에서 와야 함)")
        steady = dt_s <= 0.0
        Tp = self.T_ambient_K
        cp = cp_na(sum(self.Tf) / self.n)   # 칸 사이 열수송은 같은 cp로 (에너지 수지가 정확히 닫힌다)
        mcp = mdot * cp
        T_up = T_in
        store_W, q_pool_W = 0.0, 0.0
        newf, news = [], []
        qc = []
        for i, (c, Tf0, Ts0) in enumerate(zip(self.cells, self.Tf, self.Ts)):
            Tp = self.T_ambient_cells[i] if self.T_ambient_cells is not None else self.T_ambient_K
            if self.heat_loss:
                R1p, R2p, _ = self._resistances_per_m(Tf0, Ts0, mdot, Tp)
                g1, g2 = c.L / R1p, c.L / R2p           # W/K
            else:
                g1, g2 = 0.0, 0.0
            Cf = 0.0 if steady else rho_na(Tf0) * self.A * c.L * cp / dt_s
            Cs = 0.0 if (steady or not self.struct_cap) else self._cap_struct_per_m(Ts0) * c.L / dt_s
            # [a11 a12][Tf]   [b1]
            # [a21 a22][Ts] = [b2]
            a11, a12, b1 = Cf + mcp + g1, -g1, Cf * Tf0 + mcp * T_up
            a21, a22, b2 = -g1, Cs + g1 + g2, Cs * Ts0 + g2 * Tp
            if a22 == 0.0:     # 열손실도 열용량도 없음: 구조물 온도는 의미 없음
                Tf = b1 / a11
                Ts = Tf
            else:
                det = a11 * a22 - a12 * a21
                Tf = (b1 * a22 - a12 * b2) / det
                Ts = (a11 * b2 - a21 * b1) / det
            store_W += Cf * (Tf - Tf0) + Cs * (Ts - Ts0)
            q_pool_W += g2 * (Ts - Tp)
            qc.append(g2 * (Ts - Tp))
            newf.append(Tf)
            news.append(Ts)
            T_up = Tf
        self.Tf, self.Ts = newf, news
        self.Q_to_pool_W = q_pool_W
        self.q_cells_W = qc
        # 에너지 잔차: 저장 + 저온풀로 나간 열 = 들어온 엔탈피 - 나간 엔탈피 (0이어야 함)
        self.last_energy_residual_W = store_W + q_pool_W - mcp * (T_in - newf[-1])
        return newf[-1]

    # ---- 계통 공통 함수 모양 (연동_규약.md) -----------------------------------------------
    def init_steady(self, T_in_K: float, mdot_kg_s: float, t_s: float = 0.0) -> float:
        self.Tf = [T_in_K] * self.n
        self.Ts = [0.5 * (T_in_K + self.T_ambient_K)] * self.n
        T_out = T_in_K
        for _ in range(30):   # 열전달계수가 온도에 따라 변하므로 몇 번 반복
            prev = T_out
            T_out = self._solve(0.0, T_in_K, mdot_kg_s)
            if abs(T_out - prev) < 1e-9:
                break
        return T_out

    def step(self, dt_s: float, T_in_K: float, mdot_kg_s: float, t_s: float) -> float:
        return self._solve(dt_s, T_in_K, mdot_kg_s)

    def cell_mid_elevations(self) -> List[float]:
        return [0.5 * (c.z0 + c.z1) for c in self.cells]

    def heat_to_pool_by_height(self) -> List[Tuple[float, float]]:
        """[(Q_W, z_m), ...] 칸별로 저온풀에 준 열과 그 높이 (성층 저온풀용)."""
        return list(zip(self.q_cells_W, self.cell_mid_elevations()))

    def residence_time_s(self, mdot_kg_s: float) -> float:
        return sum(rho_na(T) * self.A * c.L for c, T in zip(self.cells, self.Tf)) / abs(mdot_kg_s)

    def UA_W_K(self, mdot_kg_s: float) -> float:
        """현재 온도에서 흐르는 소듐 -> 저온풀 전체 열통과율."""
        return sum(c.L / sum(self._resistances_per_m(Tf, Ts, mdot_kg_s)[:2])
                   for c, Tf, Ts in zip(self.cells, self.Tf, self.Ts))

    def hydraulics(self, mdot_kg_s: float) -> Dict[str, float]:
        """루프 운동량식에 넘길 값 (유동 방향으로 압력이 떨어지는 양을 +로).

        dp_loss_Pa: 마찰 + 곡관 + 플레넘 출구 손실
        dp_grav_Pa: sum(rho g dz), 올라가는 관이라 + (자연순환 부력은 루프 전체 합으로 나온다)
        EM 펌프 양정은 펌프 부품이 준다 (이 관의 S4 구간에 있음, SHRT-17은 0)
        """
        m = mdot_kg_s
        q = m * abs(m) / (2.0 * self.A ** 2)    # rho*V^2/2 * rho  ->  나중에 rho로 나눔
        dp_f = dp_k = dp_g = 0.0
        for c, T in zip(self.cells, self.Tf):
            rho = rho_na(T)
            Re = abs(m) * D_FLOW_M / (self.A * mu_na(T))
            dp_f += friction_factor(Re) * c.L / D_FLOW_M * q / rho
            if c.region in BEND_DEG:
                frac = c.L / region_lengths()[c.region]
                dp_k += frac * bend_k(BEND_DEG[c.region], BEND_RADIUS_M / D_FLOW_M) * q / rho
            dp_g += rho * G * (c.z1 - c.z0)
        dp_k += self.k_exit * q / rho_na(self.Tf[0])
        return {
            "L_over_A_m_inv": LENGTH_M / self.A,
            "dp_fric_Pa": dp_f,
            "dp_form_Pa": dp_k,
            "dp_loss_Pa": dp_f + dp_k,
            "dp_grav_Pa": dp_g,
            "z_in_m": Z_IN_M,
            "z_out_m": Z_OUT_M,
        }


# =============================================================================
# 자체 검산 (python -m components.zpipe.zpipe)
# =============================================================================

def _run_self_checks() -> None:
    ok = True

    def check(name: str, cond: bool, detail: str = "") -> None:
        nonlocal ok
        ok &= cond
        print(f"  [{'OK ' if cond else 'NG '}] {name} {detail}")

    print("1) 형상")
    for p in (1, 2, 4):
        z = ZPipe(p)
        Ls = sum(c.L for c in z.cells)
        check(f"{z.n}칸 길이 합", abs(Ls - LENGTH_M) < 1e-9, f"{Ls:.6f} m")
    check("출구 높이", abs(elevation_at(LENGTH_M) - Z_OUT_M) < 1e-9, f"{elevation_at(LENGTH_M):.4f} m")
    zs = [elevation_at(LENGTH_M * i / 200) for i in range(201)]
    check("높이가 내려가지 않음", all(b >= a - 1e-12 for a, b in zip(zs, zs[1:])))
    check("유동면적", abs(FLOW_AREA_M2 - 0.09235) < 1e-4, f"{FLOW_AREA_M2:.5f} m2")

    T_in, T_pool, m = 723.95, 625.1, 452.1   # SHRT-17 초기 (IHX 입구 유량)
    print("2) 정상상태 (SHRT-17 초기)")
    z = ZPipe(2)
    z.T_ambient_K = T_pool
    T_out = z.init_steady(T_in, m)
    UA = z.UA_W_K(m)
    Q = z.Q_to_pool_W
    cp = cp_na(T_in)
    exact = T_pool + (T_in - T_pool) * math.exp(-UA / (m * cp))
    print(f"     UA {UA/1e3:.2f} kW/K, 열손실 {Q/1e6:.3f} MW, 온도강하 {T_in - T_out:.3f} K")
    check("해석해(지수)와 비교", abs(T_out - exact) < 0.02, f"차이 {T_out - exact:+.4f} K")
    check("열수지 (m cp dT = Q)", abs(m * cp_na(sum(z.Tf) / z.n) * (T_in - T_out) - Q) < 1.0)
    U_in = UA / (math.pi * D_FLOW_M * LENGTH_M)
    check("ANL 상한보다 작음 (벽 하나만으로 2900 W/m2K)", U_in < 2900.0, f"U = {U_in:.0f} W/m2K")

    print("3) 과도 에너지 보존 (입구온도 계단 변화)")
    z = ZPipe(2)
    z.T_ambient_K = T_pool
    z.init_steady(T_in, m)
    worst = 0.0
    for k in range(50):
        z.step(0.5, T_in + 40.0, 30.0 if k > 10 else m, 0.5 * k)
        worst = max(worst, abs(z.last_energy_residual_W))
    check("에너지 잔차", worst < 1e-3, f"최대 {worst:.2e} W")

    print("4) 단열 극한 = 순수 지연")
    z = ZPipe(2, heat_loss=False)
    z.T_ambient_K = T_pool
    T0 = z.init_steady(T_in, m)
    check("단열이면 정상상태 온도강하 0", abs(T0 - T_in) < 1e-12)
    z = ZPipe(2)
    z.T_ambient_K = T_in
    z.init_steady(T_in, m)
    T1 = z.step(1.0, T_in, m, 1.0)
    check("저온풀 = 소듐 온도면 변화 없음", abs(T1 - T_in) < 1e-9)

    print("5) 수력")
    z = ZPipe(2)
    z.T_ambient_K = T_pool
    z.init_steady(T_in, m)
    h = z.hydraulics(m)
    print(f"     마찰 {h['dp_fric_Pa']/1e3:.2f} kPa, 곡관+입구 {h['dp_form_Pa']/1e3:.2f} kPa, "
          f"중력 {h['dp_grav_Pa']/1e3:.2f} kPa, L/A {h['L_over_A_m_inv']:.1f} 1/m")
    check("중력항 = rho g 3.726 m 근처", abs(h["dp_grav_Pa"] / (rho_na(T_in) * G * 3.726) - 1.0) < 0.01)
    check("역류 막음", _raises(lambda: z.step(1.0, T_in, -1.0, 0.0)))

    print("모두 통과" if ok else "실패 항목 있음")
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
