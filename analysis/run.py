"""정상 및 SHRT 시험의 네 단계 연동 재현."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from math import isclose
from pathlib import Path
from statistics import fmean

from ports import CASES, PSI, ROOT, Case, read, save
from stage1_pumps import AH, Pumps, pipe, solve
from stage3_em_zpipe import HotLeg
from stage4_ihx import Exchanger
from tools.prepare_pressure import loop_residual

from .channel_flow import DynamicCore, OrificeCore
from .core import DZ, Core
from .heat_structures import AxialZ
from .pumps import REF_DP, REF_M, ValvedPumps, signed

DEFAULT_END = {"NORMAL": 120.0, "SHRT17": 900.0, "SHRT45R": 900.0}
PROFILE_TIMES = {0, 50, 80, 105, 123, 124, 200, 300, 600, 900}


def build_case(test):
    case = Case(test)
    if test == "SHRT45R":
        # ANL Rev.2 표 3.5의 분기·우회 유량과 ARC-226 초기 압력.
        case.h0 = case.lower * 404.51 / (404.51 + 75.01)
        case.l0 = case.lower - case.h0
        case.bypass = (0.97 + 2.43 + 0.49) / 404.51
        case.active = (case.hot - case.l0) / case.h0 - case.bypass
        case.start = [case.h0 / 2, case.l0 / 2] * 2
        case.pout0 = 6.51 * PSI
    original = Pumps(case)
    if test == "SHRT45R":
        mass = case.total / 2
        suction = pipe(mass, AH, 0.303, 0.826, case.pool, 0.5)
        original.offset = [
            41.84 * PSI + suction - original.p.head_Pa(0, i, mass) for i in (1, 2)
        ]
    # 밸브의 초기 배정량이 기존 LP 경로 잔여 손실과 양립하는지 검사한다.
    reference_core = Core(case)
    reference_core.update(signed(original, case.start, 0.0, 0.0)[0], 0.0)
    lp_available = original.branch(case.start, 0, 0.0, 0.0)[1] - case.pout0
    valve_drop = lp_available - REF_DP * (case.l0 / REF_M) ** 2
    if not 0 <= valve_drop <= reference_core.extra[1] + 1e-6:
        raise ArithmeticError("정상점의 저압관 압력 예산을 확인하세요.")
    pump = ValvedPumps(original, valve_drop)
    core = OrificeCore(case, 0.61, True) if test == "SHRT45R" else DynamicCore(case)
    hot_leg = HotLeg(case)
    hot_leg.z = AxialZ(2)
    hot_leg.z.T_ambient_K = case.pool
    return pump, core, hot_leg, Exchanger(case)


def node_rows(core, time):
    """z 원점은 활성 노심 하단. 역류에서도 출력은 낮은 z부터 정렬."""
    for bank in core.banks:
        region = "LP" if bank.lp else "HP"
        common = dict(
            time_s=time,
            group=bank.i,
            region=region,
            assembly_type=bank.kind,
            assemblies=bank.n,
            group_flow_kg_s=bank.m,
            flow_per_assembly_kg_s=bank.m / bank.n,
        )
        for section, segment in (
            ("lower", bank.low),
            ("active", None),
            ("upper", bank.high),
        ):
            if segment is None:
                for i, (fuel, bond, clad, sodium) in enumerate(bank.state):
                    yield dict(
                        **common,
                        section=section,
                        cell=i + 1,
                        z_center_m=bank.z0 + (i + 0.5) * DZ,
                        sodium_K=sodium,
                        fuel_mean_K=fuel if bank.pins else None,
                        bond_sodium_K=bond if bank.pins else None,
                        clad_K=clad if bank.pins else None,
                    )
            else:
                for i, (cell, sodium) in enumerate(zip(segment.cells, segment.T)):
                    yield dict(
                        **common,
                        section=section,
                        cell=i + 1,
                        z_center_m=(cell[0] + cell[1]) / 2,
                        sodium_K=sodium,
                        fuel_mean_K=None,
                        bond_sodium_K=None,
                        clad_K=None,
                    )


def run(test, step, end, output, *, heat_shape=None, observe=None):
    pump, core, hot_leg, ihx = build_case(test)
    history, nodes = [], []
    last_step = round(end / step)
    for i in range(last_step + 1):
        time = i * step
        dt = step if i else 0.0
        if heat_shape is not None:
            heat_shape(core, time)
        if i:
            core.prepare()

            def residual(candidate):
                return loop_residual(candidate, pump, core, hot_leg, ihx, time, dt)

            flow = solve(residual, pump.x)
        else:
            flow = pump.c.start
        first, pump_info = signed(pump, flow, time, dt)
        second = core.advance(first, dt) if i else core.initialize(first)
        third = hot_leg.step(second, dt)
        fourth = ihx.step(third, dt)

        mass_residual = core.channel_mass_error if i else 0.0
        system_mass_residual = abs(
            pump_info["p1_m_kg_s"]
            + pump_info["p2_m_kg_s"]
            - fourth["mdot_kg_s"]
            - sum(port["leak_kg_s"] for port in (first, second, third, fourth))
        )
        pressure_residual = max(
            first["branch_error_Pa"],
            abs(second["merge_error_Pa"]),
            abs(fourth["p_star_Pa"]),
            core.hydraulic_error if i else 0.0,
        )
        thermal_residual = max(core.thermal_error, core.split_error, core.sh.residual)
        if (
            max(mass_residual, system_mass_residual) > 1e-8
            or pressure_residual > 1e-4
            or thermal_residual > 2e-4
        ):
            raise ArithmeticError(
                f"{test} t={time} s에서 보존식 잔차가 수치 허용치를 넘었습니다."
            )
        history.append(
            dict(
                time_s=time,
                HP1_kg_s=flow[0],
                LP1_kg_s=flow[1],
                HP2_kg_s=flow[2],
                LP2_kg_s=flow[3],
                pump1_rpm=pump_info["p1_rpm"],
                pump2_rpm=pump_info["p2_rpm"],
                lower_total_kg_s=sum(flow),
                core_out_kg_s=second["mdot_kg_s"],
                Z_out_kg_s=third["mdot_kg_s"],
                IHX_return_kg_s=fourth["mdot_kg_s"],
                pool_K=first["T_K"],
                T_HP_K=core.lower.T_HP,
                T_LP_K=core.lower.T_LP,
                core_mix_K=second["core_mix_K"],
                upper_A_K=core.upper.T_A,
                Z_in_K=second["T_K"],
                Z_out_K=third["T_K"],
                IHX_out_K=fourth["T_K"],
                IHX_secondary_out_K=fourth["secondary_out_K"],
                HP_ref_Pa=first["p_hp_Pa"],
                LP_ref_Pa=first["p_lp_Pa"],
                Z_in_ref_Pa=second["p_star_Pa"],
                Z_out_ref_Pa=third["p_star_Pa"],
                return_ref_Pa=fourth["p_star_Pa"],
                EM_head_Pa=third["em_head_Pa"],
                power_W=second["power_W"],
                HP_reverse_groups=sum(g.m < 0 for g in core.groups[0]),
                LP_reverse_groups=sum(g.m < 0 for g in core.groups[1]),
                channel_mass_residual_kg_s=mass_residual,
                system_mass_residual_kg_s=system_mass_residual,
                pressure_residual_Pa=pressure_residual,
                core_thermal_residual_W=thermal_residual,
            )
        )
        if time in PROFILE_TIMES or i == last_step:
            nodes.extend(node_rows(core, time))
        if observe is not None:
            observe(core, time, second["power_W"])
    folder = Path(output) / test
    folder.mkdir(exist_ok=True, parents=True)
    save(folder / "history.csv", history)
    save(folder / "node_temperatures.csv", nodes)
    if test != "NORMAL":
        paired, metrics = compare(test, history)
        if paired:
            save(folder / "paired.csv", paired)
            save(folder / "metrics.csv", metrics)
    print(f"{test} | {len(history)}개 시간점 · 계산 종료 {end:g}초", flush=True)
    return history


def compare(test, history):
    """보고서 벡터 그림의 판독값과 시각이 일치하는 점만 대조."""
    source = ROOT / "review" / "pumps" / f"{test}_figures.csv"
    reference = {float(r["time_s"]): r for r in read(source)}
    temp = "core_mix_K" if test == "SHRT17" else "Z_in_K"
    signal = "outlet_backup_K" if test == "SHRT17" else "zpipe_in_K"
    fields = (("HP2_kg_s", "hp2_kg_s"), ("LP2_kg_s", "lp2_kg_s"), (temp, signal))
    paired = []
    for row in history:
        t = round(row["time_s"])
        if t not in reference or not isclose(t, row["time_s"], rel_tol=0, abs_tol=1e-9):
            continue
        exp = reference[t]
        paired.append(
            dict(
                time_s=t,
                **{f"calc_{k}": row[k] for k, _ in fields},
                **{f"obs_{k}": float(exp[s]) if exp[s] else None for k, s in fields},
            )
        )
    metrics = []
    for key, _ in fields:
        lo, hi = (0, 900) if key == temp else (120, 899)
        used = [
            v for v in paired if lo <= v["time_s"] <= hi and v[f"obs_{key}"] is not None
        ]
        if not used:
            continue
        calc = fmean(r[f"calc_{key}"] for r in used)
        obs = fmean(r[f"obs_{key}"] for r in used)
        metrics.append(
            dict(
                signal=key,
                unit="K" if key == temp else "kg/s",
                first_s=used[0]["time_s"],
                last_s=used[-1]["time_s"],
                count=len(used),
                calculated_mean=calc,
                observed_mean=obs,
                mean_bias=calc - obs,
                mean_bias_percent=(100 * (calc / obs - 1) if key != temp else None),
                mean_absolute_error=fmean(
                    abs(r[f"calc_{key}"] - r[f"obs_{key}"]) for r in used
                ),
            )
        )
    return paired, metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=("all", *CASES), default="all")
    parser.add_argument(
        "--until", type=float, help="종료 시각 [s]. 생략하면 정상 120초, 사고 900초"
    )
    parser.add_argument(
        "--dt", type=float, choices=(0.5, 0.25), default=0.5, help="시간 간격 [s]"
    )
    parser.add_argument(
        "--output", type=Path, default=ROOT / "scratch" / "coupled", help="결과 폴더"
    )
    opts = parser.parse_args()
    if opts.until is not None and (
        not 0 <= opts.until <= 900
        or not isclose(opts.until / opts.dt, round(opts.until / opts.dt))
    ):
        parser.error("--until은 0~900초 범위의 시간 간격 배수여야 합니다.")
    cases = CASES if opts.case == "all" else (opts.case,)
    jobs = [
        (
            test,
            opts.dt,
            DEFAULT_END[test] if opts.until is None else opts.until,
            opts.output,
        )
        for test in cases
    ]
    if len(jobs) == 1:
        run(*jobs[0])
    else:
        with ProcessPoolExecutor(max_workers=len(jobs)) as pool:
            for future in [pool.submit(run, *job) for job in jobs]:
                future.result()


if __name__ == "__main__":
    main()
