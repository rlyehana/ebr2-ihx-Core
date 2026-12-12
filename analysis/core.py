"""집합체의 축방향 에너지수지, 연료봉의 반경 방향 열전달, 플레넘 혼합."""

from math import log, pi, sqrt

from components.ihx.ihx import (
    rho_na,
    cp_na,
    k_na,
    rho_ss304,
    cp_ss304,
    k_ss304,
    nusselt_shell,
)
from components.lower_plenum.lower_plenum import V_HP_M3, V_LP_M3
from ports import G, INPUT, read
from stage2_reactor import Reactor, pitch, types

from .heat_structures import Shield, dot, linear


def projected_area(c):
    # 가열부를 대표하는 Zone 4에 대해 최장 구간 선택의 오류를 분리한다.
    n = sum(
        int(r["count"])
        for r in read(INPUT / ("129C.csv" if c.boundary == "SHRT17" else "138B.csv"))
        if r["type"] == "Control"
    )
    pins, pieces = types["Control"]
    return n * pins * (pieces[3][1] - max(pieces, key=lambda x: x[0])[1]) * 1e-5


N = 12
DZ = 0.369 / N
CV316 = 20.25 / 4.710e-6  # ANL-75-55 316L, 700 K. 316 대용
CV304 = rho_ss304(700) * cp_ss304(700)


def VOL(flat):
    return sqrt(3) * flat**2 / 2


DUCT = VOL(0.05817) - VOL(0.05613)
INNER = VOL(0.04843) - VOL(0.04640)
ZONES = {
    "Driver": 3,
    "Partial": 3,
    "Control": 3,
    "Safety": 2,
    "XX09": 2,
    "XX10": 2,
    "Dummy": 1,
    "Blanket": 1,
    "Reflector": 1,
}


def ent(t):
    """공통 cp_na의 원시함수 J/kg. 기준 엔탈피는 차에서 소거."""
    return t * (
        1972
        + t
        * (-2.456 / 2 + t * (3.0921e-3 / 3 + t * (-1.7191e-6 / 4 + t * 3.7782e-10 / 5)))
    )


def invert(h, t):
    for _ in range(3):
        t += (h - ent(t)) / cp_na(t)
    return t


def fuel(t, du):
    if du:
        if not 573 <= t < 942:
            raise ValueError(f"블랭킷 α-U 물성표 범위 이탈 {t}")
        x, y, p, q = (573, 673, 141.3, 154.6) if t < 673 else (673, 942, 154.6, 200.2)
        return 18664 * (p + (q - p) * (t - x) / (y - x)), 22 + 0.023 * (t - 273)
    if not 273 <= t < 1283:
        raise ValueError(f"U-5Fs 고체 범위 이탈 {t}")
    c = (
        0.13964 - 1.9785e-5 * t + 3.1566e-7 * t * t
        if t < 833
        else (
            0.46364 - 0.0002615 * t
            if t < 913
            else 2.40126 - 0.0035126 * t + 1.4012e-6 * t * t
        )
    )
    tc = t - 273.15
    return 18200 * 1000 * c, 14.1 + 0.0298 * tc + 3.01e-6 * tc * tc


class Contact(Shield):
    def __init__(self, pool, rin, rout, nr):
        super().__init__(pool, nr)
        if min(rin, rout) < 0:
            raise ValueError("음의 열저항")
        for j, r, v in ((0, self.ri, rin), (-1, self.ro, rout)):
            self.gr[j] = 1 / (1 / self.gr[j] + v / (2 * pi * r * self.dz))
        self.Ri = rin / (2 * pi * self.ri * self.height)
        self.Rg = log(self.ro / self.ri) / (2 * pi * self.k * self.height)
        self.Ro = rout / (2 * pi * self.ro * self.height)


class Bank:
    """같은 집합체 묶음. 유량 및 출력은 모두 묶음 전체의 값."""

    def __init__(self, row, c):
        self.i = int(row["id"])
        k = self.kind = row["type"]
        n = self.n = int(row["count"])
        self.w = n * float(row["nominal_kg_s_per_SA"])
        self.power = n * float(row["nominal_kW_per_SA"])
        du = self.du = k == "Blanket"
        self.lp = du or (
            k == "Reflector" and self.i >= (13 if c.boundary == "SHRT17" else 12)
        )
        self.ty = ("RefL" if self.lp else "RefH") if k == "Reflector" else k
        nums, parts = types[self.ty]
        _, a, dh, *_ = parts[ZONES[k]]
        self.area = n * nums * a * 1e-5
        self.dh = dh * 0.001
        self.pins = (
            n * nums
            if k in ("Driver", "Partial", "Control", "Safety", "XX09", "Blanket")
            else 0
        )
        self.rf, self.ri, self.ro = (
            (0.005550, 0.005804, 0.006261) if du else (0.001683, 0.001905, 0.002210)
        )
        self.L = self.pins * DZ
        self.vf = pi * self.rf**2 * self.L
        self.vb = pi * (self.ri**2 - self.rf**2) * self.L
        self.vc = pi * (self.ro**2 - self.ri**2) * self.L
        self.rb = sqrt(self.rf * self.ri)
        self.rc = sqrt(self.ri * self.ro)
        # 비발열 구조재는 해당 셀 유체와 국소 열평형으로 묶는다.
        s304, s316 = 0.0, 0.0
        if k in ("Reflector", "Blanket", "XX09", "XX10"):
            s304 += DUCT
        else:
            s316 += DUCT
        if k in ("Control", "Safety", "XX09", "XX10"):
            s304 += INNER
        if k == "Reflector":
            s304 += VOL(0.05613) - self.area / n
        if k == "Dummy":
            s316 += 7 * pi * 0.01023**2
        if k == "Partial":
            s316 += 45 * pi * self.ro**2
        if k == "XX09":
            s316 += 2 * pi * self.ro**2
        if k == "XX10":
            s316 += 19 * pi * 0.004407**2
        wraps = {
            "Driver": 91,
            "Partial": 91,
            "Safety": 61,
            "Control": 61,
            "XX09": 61,
            "XX10": 19,
        }.get(k, 0)
        pitch_z = 0.153 if k in ("Driver", "Partial") else 0.1524
        rw = 0.000622
        wire_r = (0.004407 if k == "XX10" else self.ro) + rw
        s316 += wraps * pi * rw**2 * sqrt(1 + (2 * pi * wire_r / pitch_z) ** 2)
        self.plate = n * DZ * (s304 * CV304 + s316 * CV316)
        self.mass = rho_na(c.pool) * self.area * DZ
        self.bmass = rho_na(700) * self.vb
        self.clad = (CV304 if du else CV316) * self.vc
        self.state = [(c.pool,) * 4 for _ in range(N)]
        self.worst = 0.0
        self.qpeak = 0.0
        self.pe = 0.0

    def capacities(self, t):
        return [
            self.vf * fuel(t, self.du)[0],
            self.bmass * cp_na(t),
            self.clad,
            self.plate,
            self.mass * cp_na(t),
        ]

    def radial(self, state, m):
        f, b, c, t = state
        cv, k = fuel(f, self.du)
        kb = k_na(b)
        kc = k_ss304(c) if self.du else 20.25
        pe = m * cp_na(t) * self.dh / (self.area * k_na(t))
        # 접촉식 배열 블랭킷은 P/D=1. Mikityuk 적용 대신 등가 전도거리 A/P 사용
        h = (4.0 if self.du else nusselt_shell(pe, pitch)) * k_na(t) / self.dh
        scale = 2 * pi * self.L
        rs = (
            (0.25 / k + log(self.rb / self.rf) / kb) / scale,
            (log(self.ri / self.rb) / kb + log(self.rc / self.ri) / kc) / scale,
            (log(self.ro / self.rc) / kc + 1 / (self.ro * h)) / scale,
        )
        return (self.vf * cv, self.bmass * cp_na(b), self.clad), rs, pe, h, k

    def equation(self, p, m, up, dt, weights):
        """열원·축열·반경 전도를 소거. 각 셀 온도 = base - response @ q_shield."""
        inv = 1 / dt if dt else 0
        local = self.flow * m
        self.m = local
        self.eq = []
        self.base = []
        self.response = []
        prev = 0.0
        h0 = ent(up)
        for j, old in enumerate(self.state):
            t = old[-1]
            power = p * self.share * weights[j]
            source, slope = power, 0.0
            links = []
            props = None
            if self.pins:
                props = self.radial(old, local)
                for cap, r, v in zip(*props[:2], old):
                    g = 1 / r
                    den = cap * inv + slope + g
                    intercept = (cap * inv * v + source) / den
                    ratio = g / den
                    links.append((intercept, ratio))
                    source, slope = g * intercept, g * (slope + cap * inv) / den
            cp = cp_na(t)
            ref = ent(t) - cp * t
            store = (self.plate + self.mass * cp) * inv
            den = store + local * cp + slope
            temp = (source + store * t + local * (h0 - ref)) / den
            if self.lp:
                self.response.append(
                    ([v * local * prev / den for v in self.response[-1]] if j else [])
                    + [self.flow / den]
                )
            self.base.append(temp)
            h0 = ref + cp * temp
            prev = cp
            self.eq.append((links, props, power, cp, ref, store))

    def advance(self, heat, up, dt, export=False):
        new = []
        self.nodes = []
        h0 = ent(up)
        err = change = 0.0
        self.worst = 0.0
        self.qpeak = 0.0
        self.pe = float("inf")
        self.wallpk = 0.0
        self.disc = 0.0
        for j, (old, base, eq) in enumerate(zip(self.state, self.base, self.eq)):
            temp = base
            q = 0.0
            if self.lp:
                q = heat[j] * self.flow
                temp -= sum(x * y for x, y in zip(heat, self.response[j]))
            links, props, power, cp, ref, store = eq
            h = ref + cp * temp
            self.disc = max(self.disc, abs(self.m * (h - ent(temp))))
            fluid = store * (temp - old[3]) + self.m * (h - h0) + q
            h0 = h
            if self.pins:
                cap, rs, pe, film, kf = props
                self.pe = min(self.pe, pe)
                u = [temp]
                for d, b in reversed(links):
                    u.append(d + b * u[-1])
                u = tuple(reversed(u))
                source = power
                for i, r in enumerate(rs):
                    g = (u[i] - u[i + 1]) / r
                    err = max(
                        err,
                        abs(source - g - (cap[i] * (u[i] - old[i]) / dt if dt else 0)),
                    )
                    source = g
                flux = source / (2 * pi * self.ro * self.L)
                wall = temp + flux / film
                self.wallpk = max(self.wallpk, wall)
                self.worst = max(self.worst, u[0])
                self.qpeak = max(self.qpeak, flux)
                if not (273 <= u[0] < (942 if self.du else 1283)):
                    raise ValueError((self.i, j, u))
            else:
                u = (temp,) * 4
                source = power
            if not 400 < temp < 1200:
                raise ValueError((self.i, j, temp))
            new.append(u)
            err = max(err, abs(fluid - source))
            change = max(change, max(abs(x - y) for x, y in zip(old, u)))
            if export:
                self.nodes.append(
                    dict(
                        group=self.i,
                        kind=self.kind,
                        zone="LP" if self.lp else "HP",
                        count=self.n,
                        cell=j + 1,
                        z_low_cm=100 * j * DZ,
                        z_high_cm=100 * (j + 1) * DZ,
                        flow_kg_s=self.m,
                        group_cell_W=power,
                        fuel_qvol_W_m3=power / self.vf if self.pins else "",
                        fuel_mean_K=u[0] if self.pins else "",
                        bond_K=u[1] if self.pins else "",
                        clad_node_K=u[2] if self.pins else "",
                        clad_surface_K=wall if self.pins else "",
                        bulk_K=temp,
                        flux_W_m2=flux if self.pins else "",
                        h_W_m2K=film if self.pins else "",
                        Pe=pe if self.pins else "",
                        film_model=(
                            "geometry_Nu4"
                            if self.du
                            else ("Mikityuk" if 30 <= pe <= 5000 else "extrapolated")
                        )
                        if self.pins
                        else "",
                        R_fb_K_W=rs[0] if self.pins else "",
                        R_bc_K_W=rs[1] if self.pins else "",
                        R_cf_K_W=rs[2] if self.pins else "",
                        to_shield_W=q,
                    )
                )
        self.state = new
        return change, err


class Core(Reactor):
    def __init__(self, c, rin=0, rout=0, nr=48):
        super().__init__(c)
        self.chan[0].area += projected_area(c)
        self.sh = Contact(c.pool, rin, rout, nr)
        self.banks = [
            Bank(r, c)
            for r in read(
                INPUT / ("129C.csv" if c.boundary == "SHRT17" else "138B.csv")
            )
        ]
        self.groups = [[x for x in self.banks if x.lp == j] for j in range(2)]
        p = sum(x.power for x in self.banks)
        for j, grp in enumerate(self.groups):
            m = sum(x.w for x in grp)
            for x in grp:
                x.flow = x.w / m
                x.share = x.power / p
            assert abs(sum(x.area for x in grp) - self.chan[j].area) < 1e-9
            assert abs(sum(x.share for x in grp) - self.share[j]) < 1e-9

    def thermal(self, j, tin, m, p, dt, export):
        group = self.groups[j]
        reverse = m < 0
        hold = rho_na(self.c.pool) * self.chan[j].area * 0.686
        if reverse:
            # LP 역류. 배열과 전열 행렬을 모두 유동 방향으로 뒤집는다.
            if not j or not dt:
                raise ValueError("HP 합산 역류 또는 정상 역류 경계 없음")
            m = -m
            prev = self.exit[j]
            tin = self.exit[j] = invert(
                (hold * ent(prev) + dt * m * ent(self.upper.T_A)) / (hold + dt * m),
                prev,
            )
            for x in group:
                x.state.reverse()
        if j:
            Y, q0 = self.sh.prepare(dt)
            if reverse:
                Y, q0 = [v[::-1] for v in Y[::-1]], q0[::-1]
        for _ in range(1 if dt else 50):
            for x in group:
                x.equation(
                    p, m, tin, dt, self.weights[::-1] if reverse else self.weights
                )
            q = [0.0] * N
            if j:
                # LP 경계는 유량가중 등가온도. LP 전체 열량을 동일한 유량 비로 분배한다.
                a = [
                    sum(x.flow * x.base[k] for x in group) - self.c.pool
                    for k in range(N)
                ]
                B = [
                    [
                        sum(x.flow * x.response[k][col] for x in group)
                        if col <= k
                        else 0
                        for col in range(N)
                    ]
                    for k in range(N)
                ]
                bt = list(zip(*B))
                mat = [
                    [int(i == k) + dot(row, col) for k, col in enumerate(bt)]
                    for i, row in enumerate(Y)
                ]
                q = linear(mat, [dot(row, a) + v for row, v in zip(Y, q0)])
            result = [x.advance(q, tin, dt, export) for x in group]
            if dt or max(v[0] for v in result) < 1e-8:
                break
        else:
            raise ArithmeticError("초기 온도장 미수렴")
        self.thermal_error = max(self.thermal_error, max(v[1] for v in result))
        if reverse:
            q.reverse()
            for x in group:
                x.state.reverse()
                x.m = -x.m
                x.nodes.reverse()
                for cell, row in enumerate(x.nodes):
                    row.update(
                        flow_kg_s=x.m,
                        cell=cell + 1,
                        z_low_cm=cell * DZ * 100,
                        z_high_cm=(cell + 1) * DZ * 100,
                    )
        self.fluid[j] = [sum(x.flow * x.state[k][-1] for x in group) for k in range(N)]
        if j:
            self.sh.commit(self.fluid[j])
            self.thermal_error = max(
                self.thermal_error, max(abs(v - w) for v, w in zip(q, self.sh.qin))
            )
        if reverse:
            return sum(x.flow * ent(x.state[0][-1]) for x in group)
        hm = sum(x.flow * ent(x.state[-1][-1]) for x in group)
        incoming = invert(hm, self.fluid[j][-1])
        prev = self.exit[j]
        self.exit[j] = (
            invert((hold * ent(prev) + dt * m * hm) / (hold + dt * m), prev)
            if dt
            else incoming
        )

    def splitter(self, r, dt, back):
        """펌프 토출 분기점 엔탈피를 소거해 두 하부 플레넘을 함께 갱신."""
        pool = ent(self.c.pool)
        prev = (self.lower.T_HP, self.lower.T_LP)
        flow = (r["hp_kg_s"], r["lp_kg_s"])
        matrix = [[0.0, 0.0], [0.0, 0.0]]
        rhs = [0.0, 0.0]
        for i, vol in enumerate((V_HP_M3, V_LP_M3)):
            rate = self.c.rho0 * vol / dt
            matrix[i][i] = rate + max(flow[i], 0)
            rhs[i] = rate * ent(prev[i]) + max(-flow[i], 0) * (back or 0)
        for k in (1, 2):
            pair = (r[f"hp{k}_kg_s"], r[f"lp{k}_kg_s"])
            # 노심 쪽 분기점 기준. 펌프 본체와 분기점 사이의 누설은 고정 풀에 연결
            supply = max(sum(pair), 0)
            denom = supply + sum(max(-v, 0) for v in pair)
            for i, v in enumerate(pair):
                if v < 0:
                    matrix[i][i] -= v
                if v > 0:
                    rhs[i] += v * supply * pool / denom
                    for k2, w in enumerate(pair):
                        matrix[i][k2] -= v * max(-w, 0) / denom
        sol = linear(matrix, rhs)
        self.lower.T_HP, self.lower.T_LP = [invert(h, t) for h, t in zip(sol, prev)]
        self.split_error = max(abs(dot(row, sol) - v) for row, v in zip(matrix, rhs))

    def update(self, r, dt, export=False):
        c, t = self.c, r["time_s"]
        h, lp = r["hp_kg_s"], r["lp_kg_s"]
        p = self.power(c.bc_time(t))
        pin = [r["p_hp_Pa"], r["p_lp_Pa"]]
        if dt:
            dp = [self.path(j, m, dt) for j, m in enumerate((h, lp))]
        self.lower.f = h / (h + lp)
        self.split_error = 0.0
        self.thermal_error = 0.0
        back = None
        if lp < 0:
            back = self.thermal(1, self.upper.T_A, lp, p, dt, export)
        if dt:
            self.splitter(r, dt, back)
        else:
            self.lower.init_steady(r["T_K"], h + lp, t)
        mh, by, hot = c.active * h, c.bypass * h, c.hot_flow(h, lp)
        self.thermal(0, self.lower.T_HP, mh, p, dt, export)
        if lp >= 0:
            self.thermal(1, self.lower.T_LP, lp, p, dt, export)
        mix = mh * ent(self.exit[0]) + max(lp, 0) * ent(self.exit[1])
        core = invert(mix / (mh + max(lp, 0)), self.exit[0])
        inlet = invert((mix + by * ent(self.lower.T_HP)) / (hot - min(lp, 0)), core)
        if dt:
            upper = self.upper
            va, vb = upper.volumes
            a, b = upper.T_A, upper.T
            ma, mb = rho_na(a) * va / dt, rho_na(b) * vb / dt
            # A에서 LP로 나가는 역류 엔탈피는 위의 유입에 사용한 시각과 일치
            new_a = ((ma + min(lp, 0)) * ent(a) + mix + by * ent(self.lower.T_HP)) / (
                ma + hot
            )
            upper.T_in = inlet
            upper.T_A = invert(new_a, a)
            upper.T = out = invert((mb * ent(b) + hot * new_a) / (mb + hot), b)
        else:
            out = self.upper.init_steady(inlet, hot, t)
            for j, m in enumerate((h, lp)):
                self.extra[j] = pin[j] - c.pout0 - self.path(j, m, 0)[0]
            dp = [self.path(j, m, 0) for j, m in enumerate((h, lp))]
        self.old = [h, lp]
        ph, pl = [v - d[0] for v, d in zip(pin, dp)]
        self.dp = dp
        return dict(
            time_s=t,
            T_K=out,
            mdot_kg_s=hot,
            p_star_Pa=ph,
            merge_error_Pa=ph - pl,
            power_W=p,
            core_mix_K=core,
            leak_kg_s=h + lp - hot,
        )


# 표 4.26의 두 집합체 공통 절점. 1.182 m는 기존 Z-pipe 입구 높이.
Z_IN, Z_TOP, Z_OUT = -0.584, 1.055, 1.182
H = N * DZ
FLOW_AREA = VOL(0.05613)
INNER_AREA = VOL(0.04640)


# ANL/NSE-22/11 Rev.2 표 4.1~4.9 및 그림 4.2~4.9.
# (z 끝 m, 세분 수, 유로 자료 행 번호 0부터, 물질 구분). 발열부 12셀은 별도.
def sections(x):
    k = x.kind
    if k in ("Driver", "Partial"):
        return (
            -0.584,
            [(-0.399, 2, 0, "block"), (-0.211, 4, 1, "block"), (0.0, 5, 2, "block")],
            [
                (0.596, 6, 3, "gas"),
                (0.781, 5, 4, "block"),
                (0.985, 4, 5, "block"),
                (1.055, 2, 6, "open"),
            ],
        )
    if k == "Dummy":
        return (
            -0.584,
            [(-0.542, 1, 0, "open"), (0, 6, 1, "rod")],
            [
                (0.596, 6, 1, "rod"),
                (0.781, 5, 1, "rod"),
                (0.985, 4, 1, "rod"),
                (1.055, 2, 0, "open"),
            ],
        )
    if k == "Reflector":
        return (
            -0.593,
            [(-0.580, 1, 0, "plate"), (0, 4, 1, "rod")],
            [
                (0.596, 6, 1, "rod"),
                (0.781, 5, 1, "rod"),
                (0.990, 4, 1, "rod"),
                (1.055, 2, 2, "open"),
            ],
        )
    if k == "Blanket":
        return (
            -0.593,
            [(-0.563, 1, 0, "open"), (-0.211, 4, 1, "DU"), (0, 2, 1, "DU")],
            [
                (0.781, 11, 1, "DU"),
                (0.843, 1, 1, "DU"),
                (0.874, 1, 1, "Na_fill"),
                (0.993, 2, 1, "gas"),
                (1.055, 2, 0, "open"),
            ],
        )
    if k == "Control":
        return (
            -0.891,
            [
                (-0.673, 1, 0, "insert"),
                (-0.439, 4, 1, "insert"),
                (-0.211, 2, 2, "insert"),
            ],
            [
                (0.309, 6, 3, "gas"),
                (0.385, 1, 4, "insert"),
                (0.571, 5, 4, "insert"),
                (0.955, 5, 4, "insert"),
            ],
        )
    if k == "Safety":
        return (
            -0.575,
            [(-0.191, 4, 0, "insert"), (-0.161, 1, 1, "open")],
            [
                (0.435, 6, 2, "gas"),
                (0.497, 2, 3, "open"),
                (0.633, 2, 4, "insert"),
                (0.668, 1, 5, "insert"),
                (0.804, 2, 4, "insert"),
            ],
        )
    if k in ("XX09", "XX10"):
        return (
            -0.628,
            [(-0.108, 5, 0, "insert"), (0.0, 2, 1, "open")],
            [
                (0.616, 6, 2, "gas" if k == "XX09" else "rod"),
                (0.678, 3, 3, "open"),
                (0.814, 2, 4, "insert"),
                (0.849, 1, 5, "insert"),
                (0.985, 2, 4, "insert"),
            ],
        )
    raise ValueError(k)


def inventory(x, index, material):
    """집합체 한 개의 단위 길이당 냉각재 면적, 강재·비유동 Na·DU 열용량."""
    n, parts = types[x.ty]
    area = n * parts[index][1] * 1e-5
    guided = x.kind in ("Control", "Safety", "XX09", "XX10")
    steel = DUCT * (
        CV304 if x.kind in ("Reflector", "Blanket", "XX09", "XX10") else CV316
    )
    steel += INNER * CV304 if guided else 0.0
    inactive = depleted = 0.0
    if material in ("plate", "block", "insert"):
        # 내부 유로 이외를 304강으로 보는 등가 체적. 스프링과 독물질 등의 실제 질량은 미상.
        steel += max(0.0, (INNER_AREA if guided else FLOW_AREA) - area) * CV304
    elif material == "rod":
        steel = x.plate / (x.n * DZ)
    elif material == "gas":
        # 연료 기둥 위 피복관과 와이어는 포함. 기체와 빈 공간의 열저장은 생략.
        steel = (x.plate + x.clad) / (x.n * DZ)
    elif material == "DU":
        steel = (x.plate + x.clad) / (x.n * DZ)
        inactive = x.bmass * cp_na(700) / (x.n * DZ)
        depleted = x.vf * fuel(700, True)[0] / (x.n * DZ)
    elif material == "Na_fill":
        steel = (x.plate + x.clad) / (x.n * DZ)
        inactive = pi * x.ri**2 * n * rho_na(700) * cp_na(700)
    elif material != "open":
        raise ValueError(material)
    return area, steel, inactive, depleted


class Segment:
    """한 채널의 하부 또는 상부 비발열 구간. 셀 정렬은 항상 낮은 z부터."""

    def __init__(self, x, lo, parts, pool, refine=1):
        self.cells = []
        self.capacity = []
        self.mass = []
        self.T = []
        self.dz = []
        for high, count, index, code in parts:
            area, ss, na, du = inventory(x, index, code)
            count *= refine
            dz = (high - lo) / count
            if dz <= 0 or area <= 0:
                raise ValueError((x.kind, lo, high))
            for i in range(count):
                scale = dz * x.n
                self.cells.append(
                    (
                        lo + i * dz,
                        lo + (i + 1) * dz,
                        code,
                        area,
                        ss * scale,
                        na * scale,
                        du * scale,
                    )
                )
                self.mass.append(rho_na(pool) * area * scale)
                self.capacity.append((ss + na + du) * scale)
                self.dz.append(dz)
                self.T.append(pool)
            lo = high
        self.end = lo
        self.pool = pool
        self.storage = self.err = self.buoy = 0.0

    def step(self, tin, m, dt, back=False):
        """양의 m, back은 역방향 이류. 실제 Na 엔탈피로 후진 오일러를 푼다."""
        order = range(len(self.T) - 1, -1, -1) if back else range(len(self.T))
        u = tin
        hu = ent(u)
        energy = 0.0
        largest = 0.0
        w = m * dt
        if m < 0:
            raise ValueError("음의 유량 크기")
        for i in order:
            old = self.T[i]
            if not dt:
                self.T[i] = tin
                continue
            if u == old:
                continue
            if not w:  # 정지한 셀은 열원도 없다.
                u = old
                hu = ent(u)
                continue
            mass, cs = self.mass[i], self.capacity[i]
            h0 = ent(old)
            t = old
            for _ in range(5):
                correction = (
                    cs * (t - old) + mass * (ent(t) - h0) + w * (ent(t) - hu)
                ) / (cs + (mass + w) * cp_na(t))
                t -= correction
                if abs(correction) < 1.0e-10:
                    break
            if not min(u, old) - 1e-7 <= t <= max(u, old) + 1e-7:
                raise ArithmeticError("비발열부 온도 범위 이탈")
            h = ent(t)
            store = (cs * (t - old) + mass * (h - h0)) / dt
            largest = max(largest, abs(store + m * (h - hu)))
            energy += store
            self.T[i] = u = t
            hu = h
        self.storage = energy
        self.err = max(largest, abs(energy - m * (ent(tin) - hu)))
        self.buoy = G * sum(
            (rho_na(self.pool) - rho_na(v)) * dz for v, dz in zip(self.T, self.dz)
        )
        return u


class AxialCore(Core):
    """기존 활성부 12셀 4온도·차폐체 및 플레넘 방정식을 재사용한다."""

    def __init__(self, c, refine=1):
        super().__init__(c)
        self.tallies = [{}, {}]
        for x in self.banks:
            lo, low, high = sections(x)
            x.bottom = lo
            x.low = Segment(x, lo, low, c.pool, refine)
            x.z0 = x.low.end
            x.high = Segment(x, x.z0 + H, high, c.pool, refine)
            x.boundary_top = c.pool

    def shield_step(self, group, Y, q0):
        # 직전 풀이와 같은 축방향 응답행렬. 유동 방향에서 온도와 경계 열량을 동시에 푼다.
        a = [sum(x.flow * x.base[k] for x in group) - self.c.pool for k in range(N)]
        B = [
            [
                sum(x.flow * x.response[k][j] for x in group) if j <= k else 0
                for j in range(N)
            ]
            for k in range(N)
        ]
        bt = list(zip(*B))
        mat = [
            [int(i == k) + dot(row, col) for k, col in enumerate(bt)]
            for i, row in enumerate(Y)
        ]
        return linear(mat, [dot(row, a) + v for row, v in zip(Y, q0)])

    def thermal(self, j, tin, m, p, dt, export):
        group = self.groups[j]
        back = m < 0
        if back and (not j or not dt):
            raise ValueError("HP 또는 정상상태 역류")
        m = abs(m)
        for x in group:
            x.entry = (x.high if back else x.low).step(tin, x.flow * m, dt, back)
            if back:
                x.state.reverse()
        if j:
            Y, q0 = self.sh.prepare(dt)
            if back:
                Y, q0 = [row[::-1] for row in Y[::-1]], q0[::-1]
        weights = self.weights[::-1] if back else self.weights
        for _ in range(1 if dt else 50):
            for x in group:
                x.equation(p, m, x.entry, dt, weights)
            q = self.shield_step(group, Y, q0) if j else [0.0] * N
            checks = [x.advance(q, x.entry, dt, False) for x in group]
            if dt or max(v[0] for v in checks) < 1e-8:
                break
        else:
            raise ArithmeticError("초기 정상해 미수렴")
        self.thermal_error = max(self.thermal_error, max(v[1] for v in checks))
        hm = 0.0
        for x in group:
            if back:
                x.state.reverse()
                x.m = -x.m
                x.boundary_top = tin
                x.boundary_bottom = x.low.step(x.state[0][-1], -x.m, dt, True)
                hm += x.flow * ent(x.boundary_bottom)
            else:
                x.boundary_bottom = tin
                x.boundary_top = x.high.step(x.state[-1][-1], x.m, dt)
                hm += x.flow * ent(x.boundary_top)
            self.thermal_error = max(self.thermal_error, x.low.err, x.high.err)
        self.fluid[j] = [sum(x.flow * x.state[k][-1] for x in group) for k in range(N)]
        if j:
            self.sh.commit(self.fluid[j])
            if back:
                q.reverse()
            self.thermal_error = max(
                self.thermal_error, max(abs(v - w) for v, w in zip(q, self.sh.qin))
            )
        # 0.686 m의 종전 완충 노드는 사용하지 않는다.
        self.exit[j] = (
            invert(sum(x.flow * ent(x.high.T[-1]) for x in group), self.fluid[j][-1])
            if back
            else invert(hm, self.fluid[j][-1])
        )
        self.tallies[j] = {
            "lower": sum(x.flow * x.low.buoy for x in group),
            "active": G
            * DZ
            * sum(
                x.flow * sum(self.c.rho0 - rho_na(row[-1]) for row in x.state)
                for x in group
            ),
            "upper": sum(x.flow * x.high.buoy for x in group),
            "out_link": G
            * sum(
                x.flow * (Z_TOP - x.high.end) * (self.c.rho0 - rho_na(x.boundary_top))
                for x in group
            ),
        }
        if back:
            return hm

    def head_parts(self, j):
        # LP 역류에서는 하부 플레넘 갱신이 thermal 호출보다 늦으므로 연결부는 수력 해 시점에 평가한다.
        inlet = self.lower.T_LP if j else self.lower.T_HP
        dr = self.c.rho0 - rho_na(inlet)
        return dict(
            **self.tallies[j],
            in_link=G * sum(x.flow * (x.bottom - Z_IN) for x in self.groups[j]) * dr,
            plenum=G * (Z_OUT - Z_TOP) * (self.c.rho0 - rho_na(self.upper.T)),
        )

    def path(self, j, m, dt):
        # 마찰 및 관성 계산은 그대로 두고 부력만 교체한다. 이전 상태의 온도장을 사용.
        _, loss, _, inertia = super().path(j, m, dt)
        buoy = sum(self.head_parts(j).values())
        return loss - buoy + inertia, loss, buoy, inertia
