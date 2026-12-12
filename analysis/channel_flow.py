"""병렬 채널별 운동량수지와 순류·역류의 온도장 연동."""

from math import pi
from statistics import fmean

from components.ihx.ihx import friction_factor_darcy, rho_na
from components.lower_plenum.lower_plenum import V_HP_M3, V_LP_M3
from ports import G
from stage2_reactor import RL, RT, baffles, cheng, mu, types

from .core import AxialCore, DZ, N, Z_IN, Z_OUT, Z_TOP, ent, invert
from .heat_structures import dot, linear


def bundle_friction(re):
    """Re 경계 ±1%의 f Re²를 연결해 끝점 급경사와 음의 기울기를 제거."""
    for threshold in (RL, RT):
        lo, hi = threshold * 0.99, threshold * 1.01
        if lo <= re <= hi:
            y0, y1 = cheng(lo) * lo**2, cheng(hi) * hi**2
            return (y0 + (y1 - y0) * (re - lo) / (hi - lo)) / re**2
    return cheng(re)


class Channel:
    def __init__(self, bank):
        self.bank = bank
        pins, pieces = types[bank.ty]
        self.parts = []
        self.inertia = 0.0
        for length, area, diameter, *wire in pieces:
            section = pins * area * 1.0e-5 * bank.n
            diam = diameter * 0.001
            self.inertia += length / section
            self.parts.append(
                (
                    diam / section,
                    length / (2 * diam * section**2),
                    bundle_friction if wire else friction_factor_darcy,
                )
            )
        self.k = 0.0

    def freeze(self, core, inlet):
        bank = self.bank
        self.old = bank.m
        temp = fmean(row[-1] for row in bank.state)
        viscosity, rho = mu(temp), rho_na(temp)
        self.terms = [(re / viscosity, coeff / rho, f) for re, coeff, f in self.parts]
        # 지오메트리 링크는 순·역류용으로 각각 지난 시간의 양쪽 경계 온도를 쓴다.
        self.body_head = (
            bank.low.buoy
            + bank.high.buoy
            + G * DZ * sum(core.c.rho0 - rho_na(row[-1]) for row in bank.state)
        )
        self.head = tuple(
            self.body_head
            + G
            * (
                (bank.bottom - Z_IN) * (core.c.rho0 - rho_na(t_low))
                + (Z_TOP - bank.high.end) * (core.c.rho0 - rho_na(t_high))
            )
            for t_low, t_high in (
                (inlet, bank.high.T[-1]),
                (bank.low.T[0], core.upper.T_A),
            )
        )
        # 방향 전환에서 부력의 불연속을 피하려고 짧은 연결부 밀도를 셀과 플레넘의 평균으로 둔다.
        self.buoy = fmean(self.head)

    def friction(self, mass):
        absolute = abs(mass)
        if not absolute:
            return 0.0
        return (
            mass
            * absolute
            * sum(f(absolute * re) * coeff for re, coeff, f in self.terms)
        )

    def terms_at(self, mass, dt):
        return (
            self.friction(mass),
            self.k * mass * abs(mass),
            self.buoy,
            self.inertia * (mass - self.old) / dt if dt else 0.0,
        )

    def required(self, mass, dt):
        friction, entry, buoy, transient = self.terms_at(mass, dt)
        return friction + entry - buoy + transient


def partition(channels, total, dt, initial=None):
    """공통 차압 1개를 소거하는 뉴턴 반복. 모든 q와 p를 동시에 갱신한다."""
    q = initial or [c.old for c in channels]
    correction = total - sum(q)
    q = [value + c.bank.flow * correction for c, value in zip(channels, q)]
    for _ in range(35):
        p = [c.required(m, dt) for c, m in zip(channels, q)]
        if max(p) - min(p) < 5.0e-9 and abs(sum(q) - total) < 1.0e-9:
            return fmean(p), q
        s = []
        for c, m, v in zip(channels, q, p):
            eps = 1.0e-7 * max(1.0, abs(m))
            s.append((c.required(m + eps, dt) - v) / eps)
        if min(s) <= 0:
            raise ArithmeticError(("non-monotonic channel", total, dt, min(s)))
        target = (total - sum(q) + sum(v / a for v, a in zip(p, s))) / sum(
            1 / a for a in s
        )
        delta = [(target - v) / a for v, a in zip(p, s)]
        spread = max(p) - min(p)
        scale = 1.0
        for _ in range(20):
            trial = [m + scale * d for m, d in zip(q, delta)]
            p_next = [c.required(m, dt) for c, m in zip(channels, trial)]
            if max(p_next) - min(p_next) < spread:
                q = trial
                break
            scale *= 0.5
        else:
            raise ArithmeticError(("channel line search", total, dt, spread))
    raise ArithmeticError(("channel Newton", total, dt, max(p) - min(p)))


class DynamicCore(AxialCore):
    def __init__(self, case):
        super().__init__(case)
        self.channels = [[Channel(x) for x in g] for g in self.groups]

    def prepare(self):
        self.cache = {}
        self.seed = [None, None]
        self.plenum_buoy = G * (Z_OUT - Z_TOP) * (self.c.rho0 - rho_na(self.upper.T))
        for inlet, group in zip((self.lower.T_HP, self.lower.T_LP), self.channels):
            for channel in group:
                channel.freeze(self, inlet)

    def initialize(self, port):
        """기존 정상 압력과 공칭 채널 유량에서 잔여 저항을 초기화한다."""
        result = super().update(port, 0.0)
        self.prepare()
        c = self.c
        for j, (group, mass) in enumerate(zip(self.channels, self.old)):
            pin = port["p_lp_Pa" if j else "p_hp_Pa"]
            required = pin - c.pout0 - baffles(j, mass, c.pool, 0.65) + self.plenum_buoy
            for ch in group:
                ch.k = (required + ch.buoy - ch.friction(ch.old)) / ch.old**2
                if ch.k <= 0:
                    raise ArithmeticError(
                        ("negative inlet resistance", j, ch.bank.i, ch.k)
                    )
                if abs(ch.required(ch.old, 0.0) - required) > 1e-7:
                    raise ArithmeticError(("initial pressure", j, ch.bank.i))
        return result

    def distribution(self, side, mass, dt):
        key = (side, mass, dt)
        if key not in self.cache:
            group = self.channels[side]
            through = mass if side else self.c.active * mass
            need, flow = partition(group, through, dt, self.seed[side])
            loss = baffles(side, mass, self.c.pool, 0.65)
            self.cache[key] = (need + loss - self.plenum_buoy, flow)
            self.seed[side] = flow
        return self.cache[key]

    def path(self, j, m, dt):
        # Base-class warm start uses the previous model. Transient uses channel equations.
        if not hasattr(self, "cache"):
            return super().path(j, m, dt)
        return (self.distribution(j, m, dt)[0],)

    def channel_thermal(self, banks, flow, low, high, power, dt, shield):
        for x, mass in zip(banks, flow):
            reverse = mass < 0.0
            inlet = high if reverse else low
            incoming = x.high if reverse else x.low
            x.entry = incoming.step(inlet, abs(mass), dt, reverse)
            if reverse:
                x.state.reverse()
            weights = self.weights[::-1] if reverse else self.weights
            x.equation(power, abs(mass) / x.flow, x.entry, dt, weights)
        q = [0.0] * N
        if shield:
            # All matrices are expressed in physical bottom-to-top order.
            Y, q0 = self.sh.prepare(dt)
            weighted_t = [0.0] * N
            B = [[0.0] * N for _ in range(N)]
            for x, mass in zip(banks, flow):
                order = list(range(N - 1, -1, -1) if mass < 0 else range(N))
                for k, i in enumerate(order):
                    weighted_t[i] += x.flow * x.base[k]
                    for j_flow, j in enumerate(order[: k + 1]):
                        B[i][j] += x.flow * x.response[k][j_flow]
            bt = list(zip(*B))
            mat = [
                [int(i == k) + dot(row, col) for k, col in enumerate(bt)]
                for i, row in enumerate(Y)
            ]
            q = linear(
                mat,
                [
                    dot(row, [t - self.c.pool for t in weighted_t]) + v
                    for row, v in zip(Y, q0)
                ],
            )
        warm_up = warm_down = 0.0
        for x, mass in zip(banks, flow):
            reverse = mass < 0.0
            _, err = x.advance(q[::-1] if reverse else q, x.entry, dt)
            if reverse:
                x.state.reverse()
                x.boundary_top = high
                x.boundary_bottom = x.low.step(x.state[0][-1], -mass, dt, True)
                warm_down += -mass * ent(x.boundary_bottom)
            else:
                x.boundary_bottom = low
                x.boundary_top = x.high.step(x.state[-1][-1], mass, dt)
                warm_up += mass * ent(x.boundary_top)
            x.m = mass
            self.thermal_error = max(self.thermal_error, err, x.high.err, x.low.err)
        if shield:
            self.sh.commit(
                [sum(x.flow * x.state[k][-1] for x in banks) for k in range(N)]
            )
            self.thermal_error = max(
                self.thermal_error, max(abs(a - b) for a, b in zip(q, self.sh.qin))
            )
        return warm_up, warm_down

    def advance_lower(self, port, dt, old, outlet, incoming, bypass, leaked):
        c = self.c
        volume = [V_HP_M3, V_LP_M3]
        rate = [c.rho0 * v / dt for v in volume]
        matrix = [[rate[0], 0.0], [0.0, rate[1]]]
        rhs = [
            rate[j] * ent(old[j])
            + incoming[j]
            - (outlet[j] + (bypass + leaked if j == 0 else 0)) * ent(old[j])
            for j in range(2)
        ]
        pool = ent(c.pool)
        for i in (1, 2):
            pair = (port[f"hp{i}_kg_s"], port[f"lp{i}_kg_s"])
            supply = max(sum(pair), 0.0)
            denom = supply + sum(max(-v, 0.0) for v in pair)
            for j, mass in enumerate(pair):
                if mass < 0:
                    matrix[j][j] -= mass
                elif mass > 0:
                    rhs[j] += mass * supply * pool / denom
                    for k, m in enumerate(pair):
                        matrix[j][k] -= mass * max(-m, 0.0) / denom
        ans = linear(matrix, rhs)
        self.split_error = max(abs(dot(row, ans) - v) for row, v in zip(matrix, rhs))
        self.lower.T_HP, self.lower.T_LP = [invert(h, t) for h, t in zip(ans, old)]

    def advance(self, port, dt):
        c = self.c
        total = (port["hp_kg_s"], port["lp_kg_s"])
        dp, flow = zip(*(self.distribution(j, m, dt) for j, m in enumerate(total)))
        self.channel_flow = flow
        self.hydraulic_error = max(
            (
                abs(
                    ch.required(q, dt)
                    + baffles(j, m, c.pool, 0.65)
                    - self.plenum_buoy
                    - dp[j]
                )
            )
            for j, m in enumerate(total)
            for ch, q in zip(self.channels[j], flow[j])
        )
        up = [sum(max(q, 0.0) for q in f) for f in flow]
        down = [sum(max(-q, 0.0) for q in f) for f in flow]
        bypass = total[0] * c.bypass
        hot = c.hot_flow(*total)
        closure = sum(up) - sum(down) + bypass - hot
        self.channel_mass_error = abs(closure)
        if not hot > 0:
            raise ValueError(("common flow", total))
        upper = self.upper
        lower_old = (self.lower.T_HP, self.lower.T_LP)
        self.thermal_error = 0.0
        power = self.power(c.bc_time(port["time_s"]))
        enthalpy = [
            self.channel_thermal(g, f, tin, upper.T_A, power, dt, bool(j))
            for j, (g, f, tin) in enumerate(zip(self.groups, flow, lower_old))
        ]
        self.advance_lower(
            port, dt, lower_old, up, [q[1] for q in enthalpy], bypass, sum(total) - hot
        )
        mix = sum(e[0] for e in enthalpy)
        core = invert(mix / sum(up), upper.T_A)
        upper.T_in = invert(
            (mix + bypass * ent(lower_old[0])) / (sum(up) + bypass), core
        )
        # A의 역류 출구는 열계산에 사용한 이전 A의 엔탈피. 정상 방향은 암시적.
        va, vb = upper.volumes
        ma, mb = rho_na(upper.T_A) * va / dt, rho_na(upper.T) * vb / dt
        h_a = ((ma - sum(down)) * ent(upper.T_A) + mix + bypass * ent(lower_old[0])) / (
            ma + hot
        )
        h_b = (mb * ent(upper.T) + hot * h_a) / (mb + hot)
        upper.T_A, upper.T = invert(h_a, upper.T_A), invert(h_b, upper.T)
        self.old = list(total)
        ph, pl = port["p_hp_Pa"] - dp[0], port["p_lp_Pa"] - dp[1]
        self.up, self.down = up, down
        return dict(
            time_s=port["time_s"],
            T_K=upper.T,
            mdot_kg_s=hot,
            p_star_Pa=ph,
            merge_error_Pa=ph - pl,
            power_W=power,
            core_mix_K=core,
            leak_kg_s=sum(total) - hot,
        )


# ANL/NSE-22/11 Rev.2, Table 4.4, zones 1 and 2. Areas per subassembly.
REFLECTOR_PLATES = {
    "RefH": (6.413e-4, 4.658e-4, 0.02858),
    "RefL": (2.627e-4, 4.658e-4, 0.01829),
}
# ANL-ARC-226 Fig. 5.2.3.2 and text p.117. Only the clear straight span is included.
LP_TUBE_D = 0.03830
LP_TUBE_LENGTH = 0.291
LP_TUBE_AREA = pi * LP_TUBE_D**2 / 4


class PlateChannel(Channel):
    """Resolved mixing loss in a specified SAS reflector zone."""

    def __init__(self, bank, contraction, supply_tubes):
        super().__init__(bank)
        self.geometry = REFLECTOR_PLATES.get(bank.ty)
        self.contraction = contraction
        self.supply_tube = supply_tubes and bank.lp
        self.early_coeff = self.plate_coeff = 0.0
        self.rho_inlet = None
        self.mu_inlet = None
        self.explicit = False

    def freeze(self, core, inlet):
        super().freeze(core, inlet)
        self.rho_inlet = rho_na(self.bank.low.T[0])
        self.mu_inlet = mu(self.bank.low.T[0])
        if self.geometry is not None and self.contraction is not None:
            a0, a1, _ = self.geometry
            vena = min(self.contraction * a0, a1) * self.bank.n
            out = a1 * self.bank.n
            self.plate_coeff = (1 / vena - 1 / out) ** 2 / (2 * self.rho_inlet)

    def tube_loss(self, mass):
        if not self.supply_tube or not mass:
            return 0.0
        section = self.bank.n * LP_TUBE_AREA
        re = abs(mass) * LP_TUBE_D / (section * self.mu_inlet)
        return (
            friction_factor_darcy(re)
            * (LP_TUBE_LENGTH / LP_TUBE_D)
            * mass
            * abs(mass)
            / (2 * self.rho_inlet * section**2)
        )

    def split_initial(self):
        self.early_coeff = self.plate_coeff + self.tube_loss(self.old) / self.old**2
        self.k -= self.early_coeff
        self.explicit = True
        if self.k <= 0.0:
            raise ArithmeticError(
                ("resolved part exceeds operating point budget", self.bank.i, self.k)
            )

    def terms_at(self, mass, dt):
        straight, unknown, buoy, inertia = super().terms_at(mass, dt)
        plate = self.plate_coeff * mass * abs(mass) if self.explicit else 0.0
        tube = self.tube_loss(mass) if self.explicit else 0.0
        return straight, unknown + plate + tube, buoy, inertia


class OrificeCore(DynamicCore):
    def __init__(self, case, contraction, supply_tubes):
        super().__init__(case)
        self.channels = [
            [PlateChannel(x, contraction, supply_tubes) for x in group]
            for group in self.groups
        ]

    def initialize(self, port):
        out = super().initialize(port)
        for group in self.channels:
            for ch in group:
                ch.split_initial()
        return out
