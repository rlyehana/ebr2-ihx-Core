"""흑연 차폐체의 R-z 전도 및 Z-pipe 벽의 축방향 전도."""

import itertools
from math import cos, log, pi, sqrt

from components.ihx.ihx import cp_na, k_na, k_ss304, rho_na
from components.zpipe import zpipe as zp
from ports import G


def dot(u, v):
    return sum(a * b for a, b in zip(u, v, strict=True))


def linear(matrix, rhs):
    """양의 대각우세인 12개 노심 셀의 선형계. 부분 피벗 소거."""
    n = len(rhs)
    a = [row[:] + [v] for row, v in zip(matrix, rhs, strict=True)]
    for k in range(n):
        j = max(range(k, n), key=lambda i: abs(a[i][k]))
        a[k], a[j] = a[j], a[k]
        if abs(a[k][k]) < 1e-15:
            raise ArithmeticError("열수지 행렬 특이")
        for i in range(k + 1, n):
            w = a[i][k] / a[k][k]
            for j in range(k + 1, n + 1):
                a[i][j] -= w * a[k][j]
    x = [0.0] * n
    for i in reversed(range(n)):
        x[i] = (a[i][-1] - dot(a[i][i + 1 : n], x[i + 1 :])) / a[i][i]
    return x


class Shield:
    """LP 12셀과 연성하는 R-z 등가 흑연 환대. 두 단면 단열, 양쪽 반경 경계 완전 접촉.

    T는 풀 온도를 뺀 값으로 계산한다. z축 단열 경계를 갖는 격자 라플라시안을
    이산 코사인 변환으로 대각화한다. 각 모드의 r 방향 삼중대각계를 소거하면
    노심으로부터의 열유량 벡터가 Y @ (T_LP - T_pool) + q_old 꼴이 된다.
    """

    ri, ro, height = 1.727 / 2, 1.797, 0.369
    # ORNL Pub51135 Table 1, 미조사 H-451의 650 K 일정 물성. 실제 재료 미확인.
    ref = 650.0
    rho = 1776.0
    cp = -143.9883 + 3.6677 * ref - 0.0022 * ref**2 + 4.6251e-7 * ref**3
    k = 169.245 - 0.124890 * ref + 3.28248e-5 * ref**2

    def __init__(self, pool, nr=48, nz=12):
        self.pool, self.nr, self.nz = pool, nr, nz
        self.dz = self.height / nz
        # 내면에서 간격을 줄여 단시간의 열 침투를 분해한다.
        self.edges = [
            self.ri + (self.ro - self.ri) * (0.2 * (j / nr) + 0.8 * (j / nr) ** 2)
            for j in range(nr + 1)
        ]
        self.r = [(x + y) * 0.5 for x, y in zip(self.edges, self.edges[1:])]
        radii = [self.ri] + self.r + [self.ro]
        self.gr = [
            2 * pi * self.k * self.dz / log(y / x) for x, y in itertools.pairwise(radii)
        ]
        area = [pi * (y * y - x * x) for x, y in zip(self.edges, self.edges[1:])]
        self.gz = [self.k * a / self.dz for a in area]
        self.cap = [self.rho * self.cp * self.dz * a for a in area]
        self.U = [
            [
                sqrt((2 if p else 1) / nz) * cos(pi * (j + 0.5) * p / nz)
                for j in range(nz)
            ]
            for p in range(nz)
        ]
        self.UT = list(zip(*self.U))
        self.prev = [[0.0] * nr for _ in range(nz)]
        self.cache = {}

    def factor(self, dt):
        if dt in self.cache:
            return self.cache[dt]
        g = self.gr
        inv = 1 / dt if dt else 0.0
        ops = []
        for p in range(self.nz):
            lam = 2 * (1 - cos(pi * p / self.nz))
            div = [0.0] * self.nr
            # 삼중대각 행렬을 외면부터 소거
            for q in reversed(range(self.nr)):
                den = g[q] + g[q + 1] + lam * self.gz[q] + inv * self.cap[q]
                if q + 1 < self.nr:
                    den -= g[q + 1] ** 2 * div[q + 1]
                div[q] = 1 / den
            response, v = [], 1.0
            for q in range(self.nr):
                v *= div[q] * g[q]
                response.append(v)
            ops.append((div, response))
        # 모드 공간에서 다시 12셀 좌표의 전열행렬로 변환
        y = [g[0] * (1 - op[1][0]) for op in ops]
        Y = [
            [sum(a * b * c for a, b, c in zip(x, z, y)) for x in self.UT]
            for z in self.UT
        ]
        self.cache[dt] = ops, Y
        return ops, Y

    def prepare(self, dt):
        self.dt = dt
        ops, Y = self.factor(dt)
        self.offset = []
        for old, (div, _) in zip(self.prev, ops):
            b = [0.0] * self.nr
            if dt:
                v = 0.0
                for j in reversed(range(self.nr)):
                    v = div[j] * (self.cap[j] * old[j] / dt + self.gr[j + 1] * v)
                    b[j] = v
                for j in range(1, self.nr):
                    b[j] += div[j] * self.gr[j] * b[j - 1]
            self.offset.append(b)
        q = [-self.gr[0] * b[0] for b in self.offset]
        return Y, [dot(u, q) for u in self.UT]

    def commit(self, fluid):
        g, dt = self.gr, self.dt
        y = [v - self.pool for v in fluid]
        modes = [dot(u, y) for u in self.U]
        ops, _ = self.factor(dt)
        now = [
            [a + x * b for a, b in zip(off, op[1])]
            for off, op, x in zip(self.offset, ops, modes)
        ]
        left = [row[0] for row in now]
        right = [row[-1] for row in now]
        self.qin = [g[0] * (v - dot(u, left)) for u, v in zip(self.UT, y)]
        self.qout = [g[-1] * dot(u, right) for u in self.UT]
        self.Tfirst = [self.pool + dot(u, left) for u in self.UT]
        self.Tlast = [self.pool + dot(u, right) for u in self.UT]
        axial = [dot(row, self.gz) for row in now]
        az = [dot(u, axial) for u in self.UT]
        self.qz = [0.0] + [x - y for x, y in itertools.pairwise(az)] + [0.0]
        storage = [
            (dot(x, self.cap) - dot(y, self.cap)) / dt if dt else 0.0
            for x, y in zip(now, self.prev)
        ]
        self.store = [dot(u, storage) for u in self.UT]
        self.residual = max(
            abs(self.qin[j] - self.qout[j] + self.qz[j] - self.qz[j + 1] - v)
            for j, v in enumerate(self.store)
        )
        self.prev = now

    def field(self):
        return [[self.pool + dot(u, col) for col in zip(*self.prev)] for u in self.UT]


class AxialZ(zp.ZPipe):
    """원래 벽·환상 소듐 등가온도에 s 방향의 병렬 전도만 추가한다."""

    metal_area = (
        pi
        / 4
        * (
            zp.INNER_OD_M**2
            - zp.D_FLOW_M**2
            + zp.OUTER_OD_M**2
            - (zp.OUTER_OD_M - 2 * zp.OUTER_WALL_M) ** 2
        )
    )
    gap_area = pi / 4 * ((zp.OUTER_OD_M - 2 * zp.OUTER_WALL_M) ** 2 - zp.INNER_OD_M**2)
    axial = True

    def hydraulics(self, m):
        out = super().hydraulics(m)
        # 정수압 기준과 경로 적분에 동일한 중력가속도 사용
        out["dp_grav_Pa"] *= G / zp.G
        return out

    def links(self):
        al = [self.metal_area * k_ss304(t) + self.gap_area * k_na(t) for t in self.Ts]
        half = [0.5 * c.L / ka for c, ka in zip(self.cells, al)]
        return (
            [0.0]
            + [1 / (a + b) if self.axial else 0.0 for a, b in itertools.pairwise(half)]
            + [0.0]
        )

    def _solve(self, dt_s, T_in, mdot):
        if mdot < 0 or not self.heat_loss or not self.struct_cap:
            raise ValueError("순방향 이중관 열저장 시험 전용")
        inv = 1 / dt_s if dt_s else 0.0
        cp = cp_na(sum(self.Tf) / self.n)
        adv, K = mdot * cp, self.links()
        old, data = [], []
        # F_i = u + v S_i, S_i = p + q S_(i+1). 상류 유체와 벽을 차례로 소거
        u, v, p, q = T_in, 0.0, 0.0, 0.0
        for i, (cell, f, s) in enumerate(zip(self.cells, self.Tf, self.Ts)):
            pool = (
                self.T_ambient_K
                if self.T_ambient_cells is None
                else self.T_ambient_cells[i]
            )
            r1, r2, _ = self._resistances_per_m(f, s, mdot, pool)
            g1, g2 = cell.L / r1, cell.L / r2
            cf = rho_na(f) * self.A * cp * cell.L * inv
            cs = self._cap_struct_per_m(s) * cell.L * inv
            af = cf + adv + g1
            u, v = (cf * f + adv * (u + v * p)) / af, (g1 + adv * v * q) / af
            den = cs + g1 + g2 + K[i] * (1 - q) + K[i + 1] - g1 * v
            p, q = (cs * s + g2 * pool + K[i] * p + g1 * u) / den, K[i + 1] / den
            data.append((u, v, p, q))
            old.append((cf, cs, f, s, g1, g2, pool))
        nxt = 0.0
        self.Ts, self.Tf = [0.0] * self.n, [0.0] * self.n
        for i in reversed(range(self.n)):
            u, v, p, q = data[i]
            nxt = self.Ts[i] = p + q * nxt
            self.Tf[i] = u + v * nxt
        self.qs = (
            [0.0]
            + [K[j] * (self.Ts[j - 1] - self.Ts[j]) for j in range(1, self.n)]
            + [0.0]
        )
        self.q_cells_W, self.to_struct, self.stored = [], [], []
        self.local_error = 0.0
        up = T_in
        for j, (cf, cs, f, s, g1, g2, pool) in enumerate(old):
            F, S = self.Tf[j], self.Ts[j]
            q1, q2 = g1 * (F - S), g2 * (S - pool)
            self.to_struct.append(q1)
            self.q_cells_W.append(q2)
            self.stored.append(cs * (S - s))
            self.local_error = max(
                self.local_error,
                abs(cf * (F - f) - adv * (up - F) + q1),
                abs(cs * (S - s) - q1 + q2 - self.qs[j] + self.qs[j + 1]),
            )
            up = F
        self.Q_to_pool_W = sum(self.q_cells_W)
        self.last_energy_residual_W = (
            sum(self.stored)
            + self.Q_to_pool_W
            - adv * (T_in - up)
            + sum(w[0] * (T - w[2]) for T, w in zip(self.Tf, old))
        )
        return up
