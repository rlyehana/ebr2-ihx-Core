"""기존 펌프 곡선, 저압관 스로틀 밸브, 유량 부호 전달."""

from math import isfinite

from components.common import gpm_to_kgs
from components.pump.pump import tm
from ports import PSI
from stage1_pumps import AL, Pumps

# Mark-II 플레넘 사이의 기준 차압과 유량. ANL 비교표 7-4.
REF_M = gpm_to_kgs(1463.0)
REF_DP = 11.4 * PSI


def resistance(m, reference, drop):
    return drop * (m / reference) * abs(m / reference)


class ValvedPumps(Pumps):
    """기존 양정 및 관 손실에 별도 직렬 손실만 더함. 양/음 방향 동일 K."""

    def __init__(self, original, dp):
        super().__init__(original.c)
        self.offset = original.offset[:]
        self.dp0 = dp
        self.m0 = self.c.l0 / 2
        self.K = 2 * self.c.rho0 * AL**2 * dp / self.m0**2
        if not isfinite(dp) or dp < 0:
            raise ValueError("음수 또는 비유한 밸브 손실")

    def valve(self, m):
        return resistance(m, self.m0, self.dp0)

    def branch(self, x, i, t, dt, details=None):
        ph, pl, head, rpm, m = super().branch(x, i, t, dt, details)
        v = self.valve(x[2 * i + 1])
        if details is not None:
            details["lp_bare"] = details["loss"][1]
            details["valve"] = v
            details["loss"] = (details["loss"][0], details["lp_bare"] + v)
        return ph, pl - v, head, rpm, m


def raw_head(rpm, m):
    """ANL-ARC-226 식 3.1–3.7 독립 전사. 음수 거듭제곱은 팀 코드와 같은 부호 연장."""
    s = max(0.0, rpm) / 870
    w = m / 250.2
    if s > 0.55 * w:
        b, e = -0.2558, 1.9
    elif w >= 0.06:
        b, e = -0.5923, 1.9
    else:
        b, e = -0.0471, 1.0
    return 358530 * (1.174 * s * s + 0.0818 * s * w + b * w * abs(w) ** (e - 1))


def signed(a, x, t, dt):
    h, lp = x[0] + x[2], x[1] + x[3]
    if h <= 0 or a.c.hot_flow(h, lp) <= 0:
        raise ValueError(f"HP/공통 경로 역류 {t}")
    d = [{}, {}]
    r = [a.branch(x, i, t, dt, d[i]) for i in (0, 1)]
    ref = [raw_head(rpm, m) for _, _, _, rpm, m in r]
    if (
        max(abs(tm.pump_head(rpm, m) - v) for (_, _, _, rpm, m), v in zip(r, ref))
        > 1e-7
    ):
        raise ArithmeticError("NATDEMO 식 불일치")
    a.x = x[:]
    first = dict(
        time_s=t,
        T_K=a.c.pool,
        hp_kg_s=h,
        lp_kg_s=lp,
        hp1_kg_s=x[0],
        lp1_kg_s=x[1],
        hp2_kg_s=x[2],
        lp2_kg_s=x[3],
        p_hp_Pa=r[0][0],
        p_lp_Pa=r[0][1],
        leak_kg_s=r[0][4] + r[1][4] - h - lp,
        branch_error_Pa=max(abs(u - v) for u, v in zip(r[0][:2], r[1][:2])),
    )
    audit = {}
    for i, (_, _, head, rpm, m) in enumerate(r):
        off = a.offset[i] * (rpm / a.base[i]) ** 2
        data = dict(
            m_kg_s=m,
            rpm=rpm,
            rpm_csv=a.p.csv_speed_rpm(a.c.bc_time(t), i + 1),
            head_Pa=head,
            raw_Pa=ref[i],
            offset_Pa=off,
            blend_Pa=head - ref[i] - off,
            feed_Pa=d[i]["feed_loss"],
            HP_Pa=d[i]["loss"][0],
            LP_Pa=d[i]["loss"][1],
            feed_inertia_Pa=d[i]["feed_I"],
            HP_inertia_Pa=d[i]["inertia"][0],
            LP_inertia_Pa=d[i]["inertia"][1],
        )
        audit.update({f"p{i + 1}_{k}": v for k, v in data.items()})
    return first, audit
