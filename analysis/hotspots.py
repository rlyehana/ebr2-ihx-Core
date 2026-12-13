"""Track representative pin and bulk coolant temperatures at every solver step."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from ports import ROOT, save
from .core import DZ, fuel
from .run import run


CASES = ("SHRT17", "SHRT45R")
SIGNALS = (
    "fuel_center_est",
    "driver_mean",
    "driver_center_est",
    "driver_clad",
    "blanket_mean",
    "bulk",
)


def frame_time(time):
    return (time <= 150 and time % 1 == 0) or time % 10 == 0


class Hotspots:
    def __init__(self):
        self.history = []
        self.frames = []

    def sample(self, core, time, power):
        active = [
            self.active_row(bank, cell, state, time, power, fraction)
            for bank in core.banks
            for cell, (state, fraction) in enumerate(zip(bank.state, core.weights))
        ]
        drivers = [r for r in active if r["assembly_type"] == "Driver"]
        blanket = [r for r in active if r["assembly_type"] == "Blanket"]
        fueled = [r for r in active if r["fuel_center_est_K"] is not None]
        bulk = active + [
            dict(
                group=bank.i,
                assembly_type=bank.kind,
                zone=zone,
                cell=i + 1,
                z_center_m=(cell[0] + cell[1]) / 2,
                sodium_K=segment.T[i],
            )
            for bank in core.banks
            for zone, segment in (("lower", bank.low), ("upper", bank.high))
            for i, cell in enumerate(segment.cells)
        ]
        row = dict(time_s=time, power_W=power)
        traces = zip(
            SIGNALS,
            (fueled, drivers, drivers, drivers, blanket, bulk),
            (
                "fuel_center_est_K",
                "fuel_mean_K",
                "fuel_center_est_K",
                "clad_K",
                "fuel_mean_K",
                "sodium_K",
            ),
            strict=True,
        )
        for name, nodes, key in traces:
            peak = max(nodes, key=lambda r: r[key])
            for label, value in (
                ("K", peak[key]),
                ("group", peak["group"]),
                ("type", peak["assembly_type"]),
                ("z_m", peak["z_center_m"]),
                ("zone", peak["zone"]),
            ):
                row[f"{name}_{label}"] = value
        self.history.append(row)
        # Preserve full-step extrema independently of the animation sampling.
        if frame_time(time):
            self.frames.extend(active)

    @staticmethod
    def active_row(bank, i, state, time, power, fraction):
        mean, bond, clad, sodium = state
        source = power * bank.share * fraction
        qvol = center = None
        if bank.pins:
            qvol = source / bank.vf
            conductivity = fuel(mean, bank.du)[1]
            center = mean + qvol * bank.rf**2 / (8 * conductivity)
        return dict(
            time_s=time,
            group=bank.i,
            assembly_type=bank.kind,
            zone="active",
            cell=i + 1,
            z_center_m=bank.z0 + (i + 0.5) * DZ,
            fuel_qvol_W_m3=qvol,
            fuel_mean_K=mean if bank.pins else None,
            fuel_center_est_K=center,
            bond_K=bond if bank.pins else None,
            clad_K=clad if bank.pins else None,
            sodium_K=sodium,
        )

    def save(self, directory):
        save(directory / "hotspot_history.csv", self.history)
        save(directory / "temperature_frames.csv", self.frames)
        rows = []
        for name in SIGNALS:
            peak = max(self.history, key=lambda r: r[f"{name}_K"])
            rows.append(
                dict(
                    signal=name,
                    time_s=peak["time_s"],
                    temperature_K=peak[f"{name}_K"],
                    group=peak[f"{name}_group"],
                    assembly_type=peak[f"{name}_type"],
                    z_center_m=peak[f"{name}_z_m"],
                    zone=peak[f"{name}_zone"],
                )
            )
        save(directory / "peak_summary.csv", rows)


def calculate(case, directory, duration, step, rz_config=None):
    # With no R–Z data, repeat the published fixed-shape calculation.
    hotspots = Hotspots()
    rz = None
    if rz_config is not None:
        from .rz_feedback import SodiumShape

        rz = SodiumShape(rz_config)

    def observe(core, time, power):
        if rz is not None:
            rz.sample(core, time, power)
        hotspots.sample(core, time, power)

    run(
        case,
        step,
        duration,
        directory,
        heat_shape=rz.update if rz is not None else None,
        observe=observe,
    )
    hotspots.save(directory / case)
    if rz is not None:
        rz.save(directory / case)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", default="all", choices=("all", *CASES))
    parser.add_argument("--output", type=Path, default=ROOT / "scratch" / "hotspots")
    parser.add_argument("--until", type=float, default=900)
    parser.add_argument("--dt", type=float, choices=(0.125, 0.25, 0.5), default=0.5)
    parser.add_argument("--rz-xs", type=Path)
    args = parser.parse_args()
    if not 0 <= args.until <= 900 or args.until / args.dt % 1:
        parser.error("--until must be an exact multiple of --dt from 0 to 900 s")
    cases = CASES if args.case == "all" else (args.case,)
    with ProcessPoolExecutor(max_workers=len(cases)) as pool:
        jobs = [
            pool.submit(calculate, c, args.output, args.until, args.dt, args.rz_xs)
            for c in cases
        ]
        for job in jobs:
            job.result()


if __name__ == "__main__":
    main()
