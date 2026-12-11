"""압력표를 쓰지 않는 시간간격 검산과 후반부의 경로별 요구 저항 진단."""

from statistics import mean

from ports import read, save
from stage1_pumps import solve
from tools.prepare_pressure import loop_residual
from tools.pump_audit import CASES, OUT, figures, start


def advance_to(test, dt, until):
    a, b, z, hx, _ = start(test, "baseline")
    times = []
    for k in range(1, round(until / dt) + 1):
        t = k * dt

        def residual(x, t=t):
            return loop_residual(x, a, b, z, hx, t, dt)

        x = solve(residual, a.x)
        r = a.emit(x, t, dt)
        s = b.step(r, dt)
        u = z.step(s, dt)
        v = hx.step(u, dt)
        if (
            max(abs(s["merge_error_Pa"]), abs(v["p_star_Pa"]), r["branch_error_Pa"])
            > 1.0e-4
        ):
            raise ValueError(t)
        if t.is_integer():
            times.append(
                {
                    "time_s": t,
                    "hp2": x[2],
                    "lp2": x[3],
                    "hot": s["core_mix_K"] if test == "SHRT17" else s["T_K"],
                }
            )
    return (a, b, z, hx), times


def static_paths(test):
    # 후반 한 분에만 적용한다. 과도 계산이 끝난 뒤 계측 분기 유량으로 한 번 평가한다.
    (a, b, z, hx), _ = advance_to(test, 0.5, 870)
    ref = figures(test)[840:900]
    h, l = [mean(v[k] for v in ref) for k in ("hp2_kg_s", "lp2_kg_s")]
    x = [h, l, h, l]
    y = loop_residual(x, a, b, z, hx, 870, 0.0)
    d = -a.branch(x, 1, 870, 0.0)[2]
    return {
        "test": test,
        "temperature_field_s": 870,
        "HP2_figure_mean": h,
        "LP2_figure_mean": l,
        "correlation_rotor_Pa": d,
        "required_from_HP_Pa": d + y[2],
        "required_from_LP_Pa": d + y[3],
        "mismatch_Pa": y[2] - y[3],
    }


def time_check(test):
    _, f = advance_to(test, 0.25, 900)
    c = read(OUT / f"{test}_paired.csv")[1:]
    out = []
    for name in ["hp2", "lp2", "hot"]:
        for i, j in [(1, 119), (120, 899), (900, 900)]:
            errors = [
                v[name] - float(r[name + "_model"])
                for v, r in zip(f, c, strict=True)
                if i <= v["time_s"] <= j
            ]
            out.append(
                {
                    "test": test,
                    "signal": name,
                    "t0": i,
                    "t1": j,
                    "N": len(errors),
                    "fine_minus_base": mean(errors),
                    "MAE": mean(map(abs, errors)),
                    "max_abs": max(map(abs, errors)),
                }
            )
    return out


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor

    with ProcessPoolExecutor(2) as workers:
        save(OUT / "frozen_check.csv", list(workers.map(static_paths, CASES)))
        save(
            OUT / "time_check.csv",
            [line for rows in workers.map(time_check, CASES) for line in rows],
        )
