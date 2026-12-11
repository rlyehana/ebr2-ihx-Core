"""1~4단계의 압력수지로 네 유량을 함께 풀고 ①용 압력표와 검산표를 만든다."""

import argparse

from ports import CASES, INPUT, ROOT, Case, save
from stage1_pumps import Pumps, solve
from stage2_reactor import Reactor
from stage3_em_zpipe import HotLeg
from stage4_ihx import Exchanger
from tools.pump_balance import SAMPLES, balance, iterations


def loop_residual(x, a, b, z, hx, t, dt):
    """각 경로의 공급압 - 요구압 [Pa]. 반복 도중 온도장과 이전 유량은 바뀌지 않는다."""
    h1, l1, h2, l2 = x
    h, l = h1 + h2, l1 + l2
    mz = a.c.hot_flow(h, l) * a.c.z_ratio
    # path()의 첫 반환값은 마찰 + 관성 - 부력 - EM이다. ③에만 EM이 있다.
    common = z.path(mz, t, dt)[0] + hx.path(mz * a.c.hx_ratio, dt)[0]
    need_h = b.path(0, h, dt)[0] + common
    need_l = b.path(1, l, dt)[0] + common
    p1h, p1l, p2h, p2l = a.pressures(x, t, dt)
    return [p1h - need_h, p1l - need_l, p2h - need_h, p2l - need_l]


def equilibrium(a, b, z, hx, t):
    """시각 t의 온도·회전수·EM 전류를 고정해 관성이 사라진 수력 평형만 구한다."""

    # dt=0은 path와 branch에서 관성항을 0으로 처리한다. 열 상태를 다시 초기화하지 않는다.
    def static(x):
        return loop_residual(x, a, b, z, hx, t, 0.0)

    # 원래 유량을 그대로 재사용하는지 구별하기 위해 다른 값에서 반복을 시작한다.
    x = solve(static, [0.95 * v for v in a.x])
    h, l = x[0] + x[2], x[1] + x[3]
    c = a.c
    return {
        "case": c.test,
        "time_s": t,
        "transient_lower_kg_s": sum(a.x),
        "equilibrium_lower_kg_s": h + l,
        "equilibrium_hp1_kg_s": x[0],
        "equilibrium_lp1_kg_s": x[1],
        "equilibrium_hp2_kg_s": x[2],
        "equilibrium_lp2_kg_s": x[3],
        "equilibrium_pump1_kg_s": (x[0] + x[1]) * c.pump_ratio,
        "equilibrium_pump2_kg_s": (x[2] + x[3]) * c.pump_ratio,
        "equilibrium_core_kg_s": h * c.active + l,
        "equilibrium_upper_kg_s": c.hot_flow(h, l),
        "em_Pa": z.p.em_dp_Pa(c.bc_time(t)),
        "max_abs_Pa": max(map(abs, static(x))),
    }


def prepare(test, step_s=0.5, end_s=900, *, log_dir=None, all_steps=False):
    c = Case(test)
    a, b, z, hx = Pumps(c), Reactor(c), HotLeg(c), Exchanger(c)
    bc = []
    budgets, steps, frozen = [], [], []
    worst = 0
    for i in range(1 + round(end_s / step_s)):
        t = i * step_s
        dt = step_s if i else 0.0

        def residual(x, t=t, dt=dt):
            return loop_residual(x, a, b, z, hx, t, dt)

        log = log_dir is not None and (all_steps or t in SAMPLES)
        trace = [] if log else None
        try:
            x = solve(residual, a.x, trace) if i else c.start
            if log and i:
                budgets.extend(balance(a, b, z, hx, x, t, dt))
                steps.extend(iterations(test, t, trace))
            first = a.emit(x, t, dt)
            second = b.step(first, dt)
            third = z.step(second, dt)
            fourth = hx.step(third, dt)
            if log_dir is not None and t in (0, 120, 300, 600, 900):
                frozen.append(equilibrium(a, b, z, hx, t))
            if log and not i:
                # 최초 시각에는 정상 온도장과 기준 저항을 정한 뒤 검산한다.
                budgets.extend(balance(a, b, z, hx, x, t, dt))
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
    if log_dir is not None:
        save(log_dir / "pump_balance.csv", budgets)
        save(log_dir / "pump_equilibrium.csv", frozen)
        if steps:
            save(log_dir / "pump_newton.csv", steps)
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
    parser.add_argument("--test", choices=CASES, default="SHRT17")
    parser.add_argument(
        "--all-steps",
        action="store_true",
        help="모든 시각의 경로별 수지와 반복 기록을 scratch에 저장",
    )
    args = parser.parse_args()
    folder = ROOT / ("scratch" if args.all_steps else "results") / args.test
    rows = prepare(args.test, log_dir=folder, all_steps=args.all_steps)
    save(INPUT / f"pressure_{args.test}.csv", rows)
