"""펌프 원식·초기점·계통 압력수지 감사. 기존 해석 파일을 수정하지 않는다."""

from math import copysign, sqrt
from statistics import mean

from components.pump.pump import smooth_head
from components.pump.팀원_원본 import pump as team
from ports import PSI, ROOT, Case, read, save
from stage1_pumps import AH, Pumps, pipe, solve
from stage2_reactor import Reactor
from stage3_em_zpipe import HotLeg
from stage4_ihx import Exchanger
from tools.prepare_pressure import loop_residual
from tools.pump_balance import balance

OUT = ROOT / "review" / "pumps"
CASES = ("SHRT17", "SHRT45R")
TAPS = {"SHRT17": (42.9, 41.9, 6.36), "SHRT45R": (41.84, None, 6.51)}
NOMINAL = {"SHRT17": (233.18, 232.85), "SHRT45R": (240.49, 240.15)}


def arc226(rpm, flow):
    """ANL-ARC-226 Rev.1, 식 3.1~3.7. 양의 회전수·음의 역류에도 원문의 부호를 유지한다."""
    s = rpm / 870
    w = flow / 250.2
    if s > 0.55 * w:
        b3, b4 = -0.2558, 1.9
    elif w >= 0.06:
        b3, b4 = -0.5923, 1.9
    else:
        b3, b4 = -0.0471, 1.0
    return 358530 * (1.174 * s * s + 0.0818 * s * w + b3 * copysign(abs(w) ** b4, w))


def raw(test, file):
    return [
        {k: float(v) for k, v in row.items() if k != "test"}
        for row in read(ROOT / "results" / test / file)
    ]


def audit_law(test):
    c = Case(test)
    a = Pumps(c)
    rows = []
    for i in (0, 1):
        n = i + 1
        results = []
        for v in raw(test, "01_pumps.csv"):
            t = v["time_s"]
            rpm = v[f"p{n}_rpm"]
            q = v[f"p{n}_mdot_kg_s"]
            original = arc226(rpm, q)
            curve = team.pump_head(rpm, q)
            interp = smooth_head(rpm, q)
            delta = a.offset[i] * (rpm / a.base[i]) ** 2
            rawrpm = a.p.csv_speed_rpm(t, n)
            results.append(
                (
                    abs(original - curve),
                    abs(curve - interp),
                    abs(delta),
                    abs(v[f"p{n}_head_Pa"] - interp - delta),
                    abs(arc226(rawrpm, q) - original),
                )
            )
        eq, blend, adjust, check, cut = zip(*results)
        assert max(eq) < 1.0e-6 and max(check) < 1.0e-6
        rows.append(
            {
                "test": test,
                "pump": n,
                "N": len(results),
                "max_orig_error_Pa": max(eq),
                "blend_N": sum(b > 1e-6 for b in blend),
                "max_blend_Pa": max(blend),
                "time_max_blend_s": blend.index(max(blend)) / 2
                if max(blend) > 1e-6
                else None,
                "max_abs_adjustment_Pa": max(adjust),
                "max_rebuild_error_Pa": max(check),
                "max_stop_clamp_Pa": max(cut),
            }
        )
    return rows


def start(test, mode):
    c = Case(test)
    if mode == "source45":
        # 3.5 표 HP/LP 유량 합의 비만 보존하고, 기존 합계에 정규화한다.
        c.h0 = c.lower * 404.51 / (404.51 + 75.01)
        c.l0 = c.lower - c.h0
        c.bypass = (0.97 + 2.43 + 0.49) / 404.51
        c.active = (c.hot - c.l0) / c.h0 - c.bypass
        c.start = [c.h0 / 2, c.l0 / 2] * 2
    taps = TAPS[test]
    if mode in ("pressure45", "source45"):
        c.pout0 = taps[2] * PSI
    a, b, z, hx = Pumps(c), Reactor(c), HotLeg(c), Exchanger(c)
    m = c.total / 2
    suction = pipe(m, AH, 0.303, 0.826, c.pool, 0.5)
    if mode in ("pressure45", "source45"):
        a.offset = [41.84 * PSI + suction - a.p.head_Pa(0, i, m) for i in (1, 2)]
    p = a.emit(c.start, 0, 0)
    out = b.step(p, 0)
    hx.step(z.step(out, 0), 0)
    rows = []
    for i in (0, 1):
        raw_head = arc226(a.base[i], m)
        tap = taps[i]
        mref = NOMINAL[test][i]
        rows.append(
            {
                "test": test,
                "mode": mode,
                "pump": i + 1,
                "rpm": a.base[i],
                "initial_flow_kg_s": m,
                "ANL_flow_kg_s": mref,
                "raw_pump_Pa": raw_head,
                "suction_loss_Pa": suction,
                "raw_discharge_Pa": raw_head - suction,
                "ANL_measured_psi": tap,
                "ANL_discharge_Pa": None if tap is None else tap * PSI,
                "offset_Pa": a.offset[i],
                "net_head_Pa": raw_head + a.offset[i],
                "model_discharge_Pa": raw_head + a.offset[i] - suction,
                "tap_error_Pa": None
                if tap is None
                else raw_head + a.offset[i] - suction - tap * PSI,
                "raw_discharge_at_ANL_flow_Pa": arc226(a.base[i], mref)
                - pipe(mref, AH, 0.303, 0.826, c.pool, 0.5),
                "upper_model_Pa": c.pout0,
                "upper_ANL_Pa": taps[2] * PSI,
                "HP_total_kg_s": c.h0,
                "LP_total_kg_s": c.l0,
                "HP_unresolved_Pa": b.extra[0],
                "LP_unresolved_Pa": b.extra[1],
                "return_unresolved_Pa": hx.rest,
            }
        )
    return a, b, z, hx, rows


def no_offset(test):
    a, b, z, hx, _ = start(test, "baseline")
    a.offset = [0.0, 0.0]

    def res(x):
        return loop_residual(x, a, b, z, hx, 0.0, 0.0)

    y = res(a.x)
    x = solve(res, a.x)
    c = a.c
    return {
        "test": test,
        "HP1_error_Pa": y[0],
        "LP1_error_Pa": y[1],
        "HP2_error_Pa": y[2],
        "LP2_error_Pa": y[3],
        "nominal_one_kg_s": c.total / 2,
        "p1_free_kg_s": (x[0] + x[1]) * c.pump_ratio,
        "p2_free_kg_s": (x[2] + x[3]) * c.pump_ratio,
        "lower_free_kg_s": sum(x),
        "residual_Pa": max(map(abs, res(x))),
    }


def simulate(test, mode):
    a, b, z, hx, initial = start(test, mode)

    def residual(x, t):
        return loop_residual(x, a, b, z, hx, t, 0.5)

    states = []
    checks = []
    for k in range(1801):
        t = k / 2
        if k:
            x = solve(lambda trial, t=t: residual(trial, t), a.x)
            if (
                k % 2 == 0
                and t >= (51 if test == "SHRT17" else 99)
                and mode == "baseline"
            ):
                for r in balance(a, b, z, hx, x, t, 0.5):
                    loss = r["flow_loss_Pa"]
                    rotor = -r["pump_net_Pa"]
                    assert rotor > 0.0 and r["pump_rpm"] == 0
                    checks.append(
                        {
                            "test": test,
                            "time_s": t,
                            "pump": r["pump"],
                            "path": r["path"],
                            "rotor_Pa": rotor,
                            "other_Pa": loss,
                            "fraction_pct": 100 * rotor / (rotor + loss),
                            "buoy_Pa": r["buoy_total_Pa"],
                            "EM_Pa": r["em_Pa"],
                            "inertia_Pa": r["inertia_total_Pa"],
                            "residual_Pa": r["residual_Pa"],
                        }
                    )
            first = a.emit(x, t, 0.5)
            second = b.step(first, 0.5)
            third = z.step(second, 0.5)
            fourth = hx.step(third, 0.5)
            if (
                max(
                    abs(second["merge_error_Pa"]),
                    abs(fourth["p_star_Pa"]),
                    first["branch_error_Pa"],
                )
                > 1e-4
            ):
                raise ArithmeticError(t)
        else:
            first = a.emit(a.x, t, 0.0)
            second = {
                "core_mix_K": (a.c.active * a.c.h0 * b.exit[0] + a.c.l0 * b.exit[1])
                / (a.c.active * a.c.h0 + a.c.l0),
                "T_K": b.upper.T,
                "lower_hp_K": a.c.pool,
                "lower_lp_K": a.c.pool,
            }
        if not k % 2:
            states.append(
                {
                    "time_s": int(t),
                    "hp2": first["hp2_kg_s"],
                    "lp2": first["lp2_kg_s"],
                    "in_hp": second["lower_hp_K"],
                    "in_lp": second["lower_lp_K"],
                    "hot": second["core_mix_K"] if test == "SHRT17" else second["T_K"],
                }
            )
    if mode == "baseline":
        reference = raw(test, "01_pumps.csv")[::2]
        assert (
            max(
                abs(v[k] - r[k + "_kg_s"])
                for r, v in zip(reference, states, strict=True)
                for k in ("hp2", "lp2")
            )
            < 1e-6
        )
        save(OUT / (test + "_rotor.csv"), checks)
    return initial, states


def figures(test):
    return [
        {k: (float(v) if v else None) for k, v in row.items()}
        for row in read(OUT / (test + "_figures.csv"))
    ]


def compare(test, mode, states):
    ref = figures(test)
    rows = []
    for a, r in zip(states, ref, strict=True):
        t = a["time_s"]
        assert t == r["time_s"]
        row = {"time_s": t}
        for label, m, c in [
            ("hp2", r["hp2_kg_s"], a["hp2"]),
            ("lp2", r["lp2_kg_s"], a["lp2"]),
            ("sum2", r["hp2_kg_s"] + r["lp2_kg_s"], a["hp2"] + a["lp2"]),
            ("in_hp", r["in_hp_K"], a["in_hp"]),
            ("in_lp", r["in_lp_K"], a["in_lp"]),
            (
                "hot",
                r["outlet_backup_K" if test == "SHRT17" else "zpipe_in_K"],
                a["hot"],
            ),
        ]:
            row[label + "_figure"] = m
            row[label + "_model"] = c
            row[label + "_error"] = None if m is None else c - m
        rows.append(row)
    if mode == "baseline":
        save(OUT / (test + "_paired.csv"), rows)
    else:
        save(OUT / (mode + "_calculated.csv"), states)
    cuts = (
        [
            (0, 900),
            (0, 50),
            (51, 119),
            (120, 899),
            (120, 299),
            (300, 599),
            (600, 899),
            (840, 899),
            (900, 900),
        ]
        if test == "SHRT17"
        else [
            (0, 900),
            (0, 98),
            (99, 119),
            (120, 899),
            (120, 299),
            (300, 599),
            (600, 899),
            (840, 899),
            (900, 900),
        ]
    )
    metrics = []
    for label in ("hp2", "lp2", "sum2", "in_hp", "in_lp", "hot"):
        for t0, t1 in cuts:
            group = [r for r in rows[t0 : t1 + 1] if r[label + "_figure"] is not None]
            if not group:
                continue
            m = [r[label + "_figure"] for r in group]
            c = [r[label + "_model"] for r in group]
            e = [r[label + "_error"] for r in group]
            metrics.append(
                {
                    "test": test,
                    "mode": mode,
                    "signal": label,
                    "unit": "kg/s" if label.endswith("2") else "K",
                    "start_s": t0,
                    "end_s": t1,
                    "N": len(e),
                    "figure_mean": mean(m),
                    "model_mean": mean(c),
                    "bias": mean(e),
                    "MAE": mean(map(abs, e)),
                    "RMSE": sqrt(mean(d * d for d in e)),
                    "mean_bias_pct": 100 * mean(e) / mean(m)
                    if label.endswith("2")
                    else None,
                    "max_abs": max(map(abs, e)),
                }
            )
    return metrics


def main():
    law = []
    initial = []
    scores = []
    for test in CASES:
        law += audit_law(test)
        for name in (
            ["baseline"] if test == "SHRT17" else ["baseline", "pressure45", "source45"]
        ):
            init, series = simulate(test, name)
            initial += init
            scores += compare(test, name, series)
    save(OUT / "initial.csv", initial)
    save(OUT / "equation.csv", law)
    save(OUT / "no_offset.csv", [no_offset(test) for test in CASES])
    save(OUT / "scores.csv", scores)


if __name__ == "__main__":
    main()
