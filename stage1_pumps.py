"""① 고정 온도 풀에서 두 주펌프와 입구관을 거쳐 HP·LP 하부 플레넘 입구까지."""

from components.ihx.ihx import friction_factor_darcy, mu_na, rho_na
from components.pump.pump import PrimaryPumps, smooth_head
from ports import PSI, cli, port

AH, AL = 0.0722, 0.00821


def pipe(m, A, D, L, T, K=0.0):
    re = abs(m) * D / (A * mu_na(T))
    return (
        m * abs(m) / (2 * rho_na(T) * A * A) * (K + L / D * friction_factor_darcy(re))
    )


def solve(fun, guess, trace=None):
    """후방 오일러 압력 잔차(Pa)를 뉴턴법으로 푼다. 유량 하한 없음."""
    x = guess[:]
    n = len(x)
    for _ in range(32):
        r = fun(x)
        if trace is not None:
            trace.append((x[:], r[:]))
        if max(map(abs, r)) < 2e-7:
            return x
        A = [[0.0] * n for _ in x]
        for i in range(n):
            dx = 1e-6 * max(1, abs(x[i]))
            xp = x[:]
            xp[i] += dx
            for j, y in enumerate(fun(xp)):
                A[j][i] = (y - r[j]) / dx
        for i in range(n):
            k = max(range(i, n), key=lambda j: abs(A[j][i]))
            A[i], A[k] = A[k], A[i]
            r[i], r[k] = r[k], r[i]
            for j in range(i + 1, n):
                a = A[j][i] / A[i][i]
                for k in range(i, n):
                    A[j][k] -= a * A[i][k]
                r[j] -= a * r[i]
        for i in reversed(range(n)):
            r[i] = (r[i] - sum(A[i][k] * r[k] for k in range(i + 1, n))) / A[i][i]
        x = [w - d for w, d in zip(x, r)]
    raise ArithmeticError(f"수력 해 수렴 실패 {x}")


class Pumps:
    number = 1

    def __init__(self, c):
        self.c = c
        self.p = PrimaryPumps(c.boundary)
        self.x = c.start[:]
        m = c.total / 2
        self.base = [self.p.csv_speed_rpm(0, i) for i in (1, 2)]
        # 기존 17 운전점의 흡입 손실 보정. 45R은 두 펌프의 초기 순양정 평균.
        initial = [self.p.head_Pa(0, i, m) for i in (1, 2)]
        ref = (
            42.4 * PSI + pipe(m, AH, 0.303, 0.826, c.pool, 0.5)
            if c.boundary == "SHRT17"
            else sum(initial) / 2
        )
        self.offset = [ref - v for v in initial]

    def branch(self, x, i, t, dt, details=None):
        """한 펌프 i의 HP·LP 입구관 끝 환산압 [Pa]. x는 아직 반복 중인 후보 유량이다."""
        c = self.c
        h, l = x[2 * i : 2 * i + 2]
        oldh, oldl = self.x[2 * i : 2 * i + 2]
        m = (h + l) * c.pump_ratio
        rate = 1 / dt if dt else 0
        rpm = self.p.csv_speed_rpm(c.bc_time(t), i + 1)
        if c.test == "SHRT17" and t >= (42.0, 51.0)[i]:
            rpm = 0.0
        head = smooth_head(rpm, m)
        head += self.offset[i] * (rpm / self.base[i]) ** 2
        # 펌프 본체 1.074 m는 관성에만 포함한다. 회전자 손실은 head에 이미 들어 있다.
        feed_loss = pipe(m, AH, 0.303, 2.990, c.pool, 0.5)
        feed_I = 4.064 / AH * (m - (oldh + oldl) * c.pump_ratio) * rate
        feed = feed_loss + feed_I
        hp_loss = pipe(h, AH, 0.303, 6.058, c.pool, 1.8)
        hp_I = 6.058 / AH * (h - oldh) * rate
        lp_wide = pipe(l, 0.0186, 0.154, 1.214, c.pool, 0.5)
        lp_narrow = pipe(l, AL, 0.102, 13.869, c.pool, 4.2)
        lp_I = (1.214 / 0.0186 + 13.869 / AL) * (l - oldl) * rate
        ph = head - feed - hp_loss - hp_I
        pl = head - feed - lp_wide - lp_narrow - lp_I
        if details is not None:
            details.update(
                feed_loss=feed_loss,
                feed_I=feed_I,
                loss=(hp_loss, lp_wide + lp_narrow),
                inertia=(hp_I, lp_I),
            )
        return ph, pl, head, rpm, m

    def pressures(self, x, t, dt):
        return [p for i in range(2) for p in self.branch(x, i, t, dt)[:2]]

    def emit(self, x, t, dt):
        c = self.c
        h1, l1, h2, l2 = x
        a, b = [self.branch(x, i, t, dt) for i in (0, 1)]
        h, l = h1 + h2, l1 + l2
        if min(h, l) <= 0:
            raise ValueError(f"{t} s HP 또는 LP 합산 역류")
        self.x = x[:]
        return port(
            c,
            t,
            1,
            c.pool,
            h + l,
            (h * a[0] + l * a[1]) / (h + l),
            hp_kg_s=h,
            lp_kg_s=l,
            hp1_kg_s=h1,
            lp1_kg_s=l1,
            hp2_kg_s=h2,
            lp2_kg_s=l2,
            p_hp_Pa=a[0],
            p_lp_Pa=a[1],
            p1_mdot_kg_s=a[4],
            p2_mdot_kg_s=b[4],
            p1_rpm=a[3],
            p2_rpm=b[3],
            p1_head_Pa=a[2],
            p2_head_Pa=b[2],
            p1_in_K=c.pool,
            p1_out_K=c.pool,
            p2_in_K=c.pool,
            p2_out_K=c.pool,
            leak_kg_s=a[4] + b[4] - h - l,
            branch_error_Pa=max(abs(a[0] - b[0]), abs(a[1] - b[1])),
        )

    def step(self, r, dt):
        """고정된 하부 HP·LP 압력 이력으로 ①만 다시 푼다. 전체 유량 결정은 tools.prepare_pressure에 있다."""
        t = r["time_s"]
        target = [r["p_hp_Pa"], r["p_lp_Pa"]] * 2

        def residual(x):
            return [p - y for p, y in zip(self.pressures(x, t, dt), target)]

        x = solve(residual, self.x) if dt else self.x[:]
        if max(map(abs, residual(x))) > 1e-4:
            raise ValueError("초기 압력과 운전점 불일치")
        return self.emit(x, t, dt)


if __name__ == "__main__":
    cli(Pumps)
