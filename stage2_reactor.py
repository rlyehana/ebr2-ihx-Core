"""② 하부 플레넘, 두 영역의 열저장 노심, 상부 플레넘. 기준 모델은 기존 유로망이다."""

from math import log, log10, pi

from components.common import power_schedule
from components.ihx import ihx
from components.lower_plenum.lower_plenum import LowerPlenum
from components.upper_plenum.upper_plenum import UpperPlenum
from ports import INPUT, G, cli, port, read

rho, mu, cp = ihx.rho_na, ihx.mu_na, ihx.cp_na
# ANL/NSE-22/11 Rev.2, tables 4.1-9. Length m, area per pin in 1e-5 m², Dh mm. Last flag for wire bundle.
driver = [
    (0.185, 2.358, 137.8),
    (0.188, 1.294, 14.09),
    (0.211, 2.358, 156.7),
    (0.596, 1.342, 2.689, 1),
    (0.185, 2.358, 137.7),
    (0.204, 1.294, 14.09),
    (0.069, 2.999, 56.13),
]
types = {
    "Driver": (91, driver),
    "Partial": (
        46,
        [
            (x[0], a, *x[2:])
            for x, a in zip(driver, [4.664, 2.559, 4.664, 2.655, 4.664, 2.559, 5.932])
        ],
    ),
    "Control": (
        61,
        [
            (0.217, 0.8659, 13.28),
            (0.234, 1.004, 14.59),
            (0.228, 0.5249, 20.19),
            (0.519, 1.40, 2.737, 1),
            (0.645, 0.7852, 3.758),
        ],
    ),
    "Safety": (
        61,
        [
            (0.384, 0.8601, 13.43),
            (0.030, 29.83, 452.9),
            (0.596, 1.401, 2.739, 1),
            (0.062, 3.057, 46.41),
            (0.272, 1.363, 11.27),
            (0.035, 2.733, 31.66),
        ],
    ),
    "Dummy": (7, [(0.111, 38.98, 56.13), (1.527, 6.106, 2.653)]),
    "Blanket": (19, [(0.091, 14.36, 56.13), (1.556, 2.047, 1.652)]),
    "XX09": (
        59,
        [
            (0.520, 0.3355, 15.88),
            (0.108, 3.161, 46.41),
            (0.616, 1.448, 2.739, 1),
            (0.062, 3.161, 46.41),
            (0.272, 1.409, 11.27),
            (0.035, 2.825, 31.66),
        ],
    ),
    "XX10": (
        19,
        [
            (0.520, 1.042, 15.88),
            (0.108, 9.815, 46.41),
            (0.616, 3.591, 3.579),
            (0.062, 9.815, 46.41),
            (0.272, 4.376, 11.27),
            (0.035, 8.774, 31.66),
        ],
    ),
}
for key, aa, dd in [("RefH", 64.13, 28.58), ("RefL", 26.27, 18.29)]:
    types[key] = (1, [(0.013, aa, dd), (1.570, 46.58, 3.591), (0.064, 272.9, 56.13)])
# SAM Theory Manual 2025 eq. 6.28, shared nominal pitch for wire-wrapped portions.
pitch = 5.664 / 4.42
lead = 152.4 / 4.42
CL = (-974.6 + 1612 * pitch - 598.5 * pitch**2) * lead ** (0.06 - 0.085 * pitch)
CT = (
    (0.8063 - 0.9022 * log10(lead) + 0.3526 * log10(lead) ** 2)
    * pitch**9.7
    * lead ** (1.78 - 2 * pitch)
)
RL = 300 * 10 ** (1.7 * (pitch - 1))
RT = 1e4 * 10 ** (0.7 * (pitch - 1))


def cheng(re):
    if re <= 0:
        return 0.0
    if re <= RL:
        return CL / re
    if re >= RT:
        return CT / re**0.18
    w = log(re / RL) / log(RT / RL)
    return CL / re * (1 - w) ** (1 / 3) + CT / re**0.18 * w ** (1 / 3)


def sq(x):
    return x * abs(x)


def dyn(x, A, t):
    return sq(x) / (2 * rho(t) * A * A)


class Channel:
    def __init__(self, grp, j):

        self.number = sum(r[2] for r in grp)
        total = sum(r[2] * r[4] for r in grp)
        self.pieces = []
        self.inertia = 0
        self.area = 0
        for i, ty, n, q, m in grp:
            a = m / total
            N, parts = types[("RefL" if j else "RefH") if ty == "Reflector" else ty]
            for L, ap, mm, *w in parts:
                A = N * ap * 1e-5
                d = mm * 0.001
                if L == max(x[0] for x in parts):
                    self.area += A * n
                self.inertia += n * a * a * L / A
                self.pieces.append(
                    (
                        n * a * a * a * L / d / (2 * A * A),
                        a * d / A,
                        cheng if w else ihx.friction_factor_darcy,
                    )
                )
        # Lookup is F/Re-scaled with a fixed area share. Independent of temperature after factoring viscosity.
        self.tab = [self.direct(10 ** (k / 240)) for k in range(9 * 240 + 1)]

    def direct(self, x):
        return sum(u * f(v * x) for u, v, f in self.pieces)

    def dp(self, m, T):
        if m == 0:
            return 0.0
        x = abs(m) / mu(T)
        k = 240 * log10(x)
        i = int(k)
        a = (
            self.direct(x)
            if not 0 <= k < len(self.tab) - 1
            else self.tab[i] + (k - i) * (self.tab[i + 1] - self.tab[i])
        )
        return a * sq(m) / rho(T)


def plate(m, n, d, t, cd):
    return dyn(m, pi * d * d * n / 4, t) / cd**2


def baffles(j, m, t, cd):
    if not j:
        return plate(m, 40, 0.11748, t, cd)
    return plate(m, 50, 0.0889, t, cd) + plate(m, 592, 0.02681, t, cd)


def mix(t, u, m, dt, mass):
    a = dt * m / mass
    return (t + a * u) / (1 + a)


def thermal_core(f, s, tin, m, p, area, share, weights, dt, cap=3.0e6):
    # Prescribed heat split from nominal channel powers. 12 axial cells per region.
    ns = []
    nf = []
    u = tin
    N = len(f)

    for a, b, q in zip(f, s, weights):
        c = cp(a)
        ad = m * c
        cf = area * 0.369 * 850 * c / N / dt
        cs = cap * share / N / dt
        ua = 1.0e6 * share / N
        ge = ua / (ua + cs)
        v = (cf * a + ad * u + ge * (b * cs + p * q)) / (cf + ad + cs * ge)
        ns.append((cs * b + p * q + ua * v) / (cs + ua))
        nf.append(v)
        u = v
    return nf, ns


def channels(test):
    run = "129C" if test == "SHRT17" else "138B"
    data = read(INPUT / (run + ".csv"))
    groups = [[], []]
    for r in data:
        i, kind = int(r["id"]), r["type"]
        lp = kind == "Blanket" or (
            kind == "Reflector" and i >= (13 if test == "SHRT17" else 12)
        )
        groups[int(lp)].append(
            (
                i,
                kind,
                int(r["count"]),
                float(r["nominal_kW_per_SA"]),
                float(r["nominal_kg_s_per_SA"]),
            )
        )
    chan = [Channel(g, j) for j, g in enumerate(groups)]
    if [x.number for x in chan] != [127, 510]:
        raise ValueError("영역별 집합체 수 오류")
    power = [sum(n * q for i, ty, n, q, m in grp) for grp in groups]
    axial = [0.0] * 12
    for row in read(INPUT / "qvol_cell_proxy.csv"):
        if row["test"] == test:
            axial[int(row["z_index"]) - 1] += float(row["group_node_W"])
    if min(axial) <= 0:
        raise ValueError("발열 분율 누락")
    return chan, [p / sum(power) for p in power], [p / sum(axial) for p in axial]


class Reactor:
    number = 2

    def __init__(self, c):
        self.c = c
        self.chan, self.share, self.weights = channels(c.boundary)
        self.power = power_schedule(c.boundary)
        self.lower = LowerPlenum()
        self.upper = UpperPlenum(mode="two_zone")
        self.old = [c.h0, c.l0]
        self.extra = [0.0, 0.0]
        self.fluid = [[], []]
        self.solid = [[], []]
        self.exit = [c.pool] * 2

    def path(self, j, m, dt):
        """하부 입구에서 상부 출구까지 요구되는 환산 차압. 부력은 손실에서 뺀다."""
        c = self.c
        unit = self.chan[j]
        a = 1.0 if j else c.active
        ref = (c.h0, c.l0)[j]
        T = sum(self.fluid[j]) / 12
        loss = (
            baffles(j, m, c.pool, 0.65)
            + unit.dp(m * a, T)
            + self.extra[j] * sq(m / ref)
        )
        buoy = G * (
            1.182 * c.rho0
            - 0.369 * sum(map(rho, self.fluid[j])) / 12
            - 0.686 * rho(self.exit[j])
            - 0.127 * rho(self.upper.T)
        )
        inertia = unit.inertia * a * (m - self.old[j]) / dt if dt else 0.0
        return loss - buoy + inertia, loss, buoy, inertia

    def warm(self, j, T, m, P):
        for q in self.weights:
            up = T
            for _ in range(16):
                T = up + P * self.share[j] * q / (m * cp(T))
            self.fluid[j].append(T)
            self.solid[j].append(T + P * q * 12 / 1e6)
        self.exit[j] = T

    def step(self, r, dt):
        c = self.c
        t = r["time_s"]
        h, l = r["hp_kg_s"], r["lp_kg_s"]
        if min(h, l) <= 0 or abs(h + l - r["mdot_kg_s"]) > 1e-6:
            raise ValueError("HP/LP 합산 유량 확인")
        P = self.power(self.c.bc_time(t))
        pin = [r["p_hp_Pa"], r["p_lp_Pa"]]
        if dt:
            dp = [self.path(j, m, dt) for j, m in enumerate((h, l))]
        self.lower.f = h / (h + l)
        if dt:
            self.lower.step(dt, r["T_K"], h + l, t)
        else:
            self.lower.init_steady(r["T_K"], h + l, t)
        for j, (m, T) in enumerate(
            ((h * c.active, self.lower.T_HP), (l, self.lower.T_LP))
        ):
            if dt:
                area = self.chan[j].area
                self.fluid[j], self.solid[j] = thermal_core(
                    self.fluid[j],
                    self.solid[j],
                    T,
                    m,
                    P * self.share[j],
                    area,
                    self.share[j],
                    self.weights,
                    dt,
                )
                self.exit[j] = mix(
                    self.exit[j], self.fluid[j][-1], m, dt, 850 * area * 0.686
                )
            else:
                self.warm(j, T, m, P)
        mh = h * c.active
        by = h * c.bypass
        hot = c.hot_flow(h, l)
        core = (mh * self.exit[0] + l * self.exit[1]) / (mh + l)
        inlet = ((mh + l) * core + by * self.lower.T_HP) / hot
        if dt:
            out = self.upper.step(dt, inlet, hot, t)
        else:
            out = self.upper.init_steady(inlet, hot, t)
            for j, m in enumerate((h, l)):
                self.extra[j] = pin[j] - c.pout0 - self.path(j, m, 0)[0]
            dp = [self.path(j, m, 0) for j, m in enumerate((h, l))]
        self.old = [h, l]
        ph, pl = [p - d[0] for p, d in zip(pin, dp)]
        return port(
            c,
            t,
            2,
            out,
            hot,
            ph,
            T_in_K=r["T_K"],
            mdot_in_kg_s=h + l,
            power_W=P,
            lower_hp_K=self.lower.T_HP,
            lower_lp_K=self.lower.T_LP,
            core_hp_kg_s=mh,
            core_lp_kg_s=l,
            bypass_kg_s=by,
            core_hp_K=self.exit[0],
            core_lp_K=self.exit[1],
            core_mix_K=core,
            upper_in_K=inlet,
            upper_A_K=self.upper.T_A,
            leak_kg_s=h + l - hot,
            hp_loss_Pa=dp[0][1],
            lp_loss_Pa=dp[1][1],
            hp_buoy_Pa=dp[0][2],
            lp_buoy_Pa=dp[1][2],
            hp_inertia_Pa=dp[0][3],
            lp_inertia_Pa=dp[1][3],
            merge_error_Pa=ph - pl,
        )

    def nodes(self, t):
        for j, region in enumerate(("HP", "LP")):
            for k, (f, s, q) in enumerate(
                zip(self.fluid[j], self.solid[j], self.weights)
            ):
                yield {
                    "time_s": t,
                    "region": region,
                    "node": k + 1,
                    "z_lo_m": 0.369 * k / 12,
                    "z_hi_m": 0.369 * (k + 1) / 12,
                    "source_W": self.power(self.c.bc_time(t)) * self.share[j] * q,
                    "Na_K": f,
                    "effective_solid_K": s,
                }


if __name__ == "__main__":
    cli(Reactor)
