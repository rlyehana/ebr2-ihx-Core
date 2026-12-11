"""선택한 시험의 1단계 입구관 말단 압력표만 만든다. 일반 4단계 실행에는 필요 없다."""

import argparse

from ports import INPUT, Case, save
from stage1_pumps import Pumps, solve
from stage2_reactor import Reactor
from stage3_em_zpipe import HotLeg
from stage4_ihx import Exchanger


def prepare(test, step_s=0.5, end_s=900):
    c = Case(test)
    a, b, z, hx = Pumps(c), Reactor(c), HotLeg(c), Exchanger(c)
    bc = []
    worst = 0
    for i in range(1 + round(end_s / step_s)):
        t = i * step_s
        dt = step_s if i else 0.0

        def residual(x, t=t, dt=dt):
            h, l = x[0] + x[2], x[1] + x[3]
            m = c.hot_flow(h, l) * c.z_ratio
            common = z.path(m, t, dt)[0] + hx.path(m * c.hx_ratio, dt)[0]
            need = [b.path(j, v, dt)[0] + common for j, v in enumerate((h, l))]
            return [p - need[k % 2] for k, p in enumerate(a.pressures(x, t, dt))]

        try:
            x = solve(residual, a.x) if i else c.start
            first = a.emit(x, t, dt)
            second = b.step(first, dt)
            third = z.step(second, dt)
            fourth = hx.step(third, dt)
        except Exception as e:
            raise RuntimeError(f"{test} t={t} s") from e
        worst = max(
            worst,
            abs(fourth["p_star_Pa"]),
            abs(second["merge_error_Pa"]),
            first["branch_error_Pa"],
        )
        bc.append(
            {
                "test": test,
                "stage": 0,
                "time_s": t,
                "pool_K": c.pool,
                "p_hp_Pa": first["p_hp_Pa"],
                "p_lp_Pa": first["p_lp_Pa"],
            }
        )
    if worst > 1e-4:
        raise ArithmeticError(worst)
    print(
        test,
        "max residual [Pa]",
        worst,
        "t0 coefficients [Pa]",
        a.offset,
        b.extra,
        hx.rest,
    )
    print("final", x, fourth["T_K"])
    return bc


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--test", choices=["SHRT17", "SHRT45R"], default="SHRT17")
    a = parser.parse_args()
    save(INPUT / f"pressure_{a.test}.csv", prepare(a.test))
