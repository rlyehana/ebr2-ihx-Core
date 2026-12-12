"""저장소의 결과 CSV로 온도와 유량 비교 그림을 그린다. matplotlib 선택 의존성."""

import argparse
import csv
import os
import tempfile
from pathlib import Path

os.environ.setdefault(
    "MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "mpl-ebr2-coupled")
)
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_INPUT = ROOT / "results" / "coupled"
BLUE, ORANGE, INK, GRAY, GREEN = "#125F9C", "#BA482B", "#183447", "#4E687B", "#00786E"


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def series(ax, data, key, title, window, ylabel):
    t = [float(row["time_s"]) for row in data]
    for prefix, color, label in (
        ("calc", BLUE, "Calculated"),
        ("obs", ORANGE, "ANL measured curve"),
    ):
        y = [
            float(row[f"{prefix}_{key}"]) if row[f"{prefix}_{key}"] else float("nan")
            for row in data
        ]
        ax.plot(t, y, color=color, label=label, lw=2.1 if prefix == "calc" else 1.2)
    ax.set(xlim=window, xlabel="Time (s)", ylabel=ylabel)
    ax.set_title(title, loc="left", weight="bold")


def plot(data, destination):
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.alpha": 0.23,
            "axes.axisbelow": True,
            "text.color": INK,
            "axes.labelcolor": GRAY,
            "axes.titlecolor": INK,
            "xtick.color": GRAY,
            "ytick.color": GRAY,
            "legend.frameon": False,
        }
    )
    fig, axes = plt.subplots(2, 3, figsize=(16, 8.6))
    fig.subplots_adjust(
        left=0.064, right=0.975, top=0.80, bottom=0.125, wspace=0.34, hspace=0.56
    )
    fig.text(0.055, 0.935, "EBR-II primary sodium loop", fontsize=25, weight="bold")
    fig.text(
        0.055,
        0.886,
        "Nominal operation and two pump trip tests  /  Flow and temperature",
        fontsize=14,
        color=GRAY,
    )
    a, b, c = axes[0]
    d, e, f = axes[1]
    normal = read(data / "NORMAL" / "node_temperatures.csv")
    driver = [row for row in normal if row["time_s"] == "0.0" and row["group"] == "1"]
    z = [100 * float(row["z_center_m"]) for row in driver]
    a.axvspan(0, 36.9, color="#F4DEAD", alpha=0.46)
    for key, label, color in (
        ("sodium_K", "Bulk sodium", BLUE),
        ("fuel_mean_K", "Fuel mean", ORANGE),
        ("clad_K", "Cladding", GREEN),
    ):
        a.plot(
            z,
            [float(row[key]) if row[key] else float("nan") for row in driver],
            label=label,
            color=color,
            lw=2,
        )
    a.set(xlabel="Height z (cm)", ylabel="Temperature (K)")
    a.set_title("Normal  /  Driver G1 at t = 0 s", loc="left", weight="bold")
    a.legend(fontsize=8, loc="upper left")
    a.text(6, 633, "Heated", fontsize=9, color="#926126")
    first = read(data / "NORMAL" / "history.csv")[0]
    temps = [float(first[k]) for k in ("pool_K", "Z_in_K", "Z_out_K", "IHX_out_K")]
    d.plot(range(4), temps, c=BLUE, marker="o", lw=2)
    d.set(ylim=(605, 750), ylabel="Temperature (K)", xlim=(-0.14, 3.15))
    d.set_xticks(range(4), ["Pump out", "Upper out", "Z-pipe out", "IHX out"])
    for i, v in enumerate(temps):
        d.annotate(
            f"{v:.1f}",
            (i, v),
            xytext=(0, 9),
            textcoords="offset points",
            ha="center",
            color=BLUE,
            fontsize=8,
        )
    d.set_title("Normal  /  Four interface temperatures", loc="left", weight="bold")

    shrt17 = read(data / "SHRT17" / "paired.csv")
    shrt45 = read(data / "SHRT45R" / "paired.csv")
    series(
        b,
        shrt17,
        "LP2_kg_s",
        "SHRT-17  /  Pump 2 low-pressure branch",
        (42, 204),
        "Flow (kg/s)",
    )
    b.axhline(0, c=GRAY, lw=1)
    b.axvspan(54, 161.5, alpha=0.13, color=BLUE)
    b.set_ylim(-0.69, 1.55)
    series(
        e,
        shrt17,
        "core_mix_K",
        "SHRT-17  /  Mixed core outlet",
        (35, 270),
        "Temperature (K)",
    )
    e.legend(fontsize=8, loc="upper right")
    series(
        c,
        shrt45,
        "LP2_kg_s",
        "SHRT-45R  /  Pump 2 low-pressure branch",
        (120, 900),
        "Flow (kg/s)",
    )
    c.set_ylim(0.85, 2.7)
    series(
        f, shrt45, "Z_in_K", "SHRT-45R  /  Z-pipe inlet", (40, 340), "Temperature (K)"
    )
    f.axvspan(70, 200, alpha=0.11, color=GRAY)
    f.text(89, 797, "Measurement gap", color=GRAY, fontsize=9)
    fig.text(
        0.055,
        0.037,
        "ANL/NSE-22/11 Rev.2 digitized data. The SHRT-17 outlet signal is the backup thermocouple combination.",
        fontsize=10,
        color=GRAY,
    )
    fig.savefig(destination, dpi=150)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DEFAULT_INPUT)
    opts = parser.parse_args()
    plot(opts.data, opts.data / "overview.png")
