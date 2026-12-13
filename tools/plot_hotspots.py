"""Render the R–Z sodium sensitivity and model temperature maxima."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.animation import FuncAnimation, PillowWriter  # noqa: E402
import numpy as np  # noqa: E402


BLUE, RED, TEAL = "#205e93", "#a53b24", "#217971"


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def render(directory, label, animate=True):
    history = read(directory / "hotspot_history.csv")
    frames = read(directory / "temperature_frames.csv")
    full_t = np.array([float(r["time_s"]) for r in history])
    peak = {r["signal"]: r for r in read(directory / "peak_summary.csv")}
    peak_time = float(peak["fuel_center_est"]["time_s"])
    peak_temperature = float(peak["fuel_center_est"]["temperature_K"])
    with np.load(directory / "rz_frames.npz") as archive:
        time, phi, heat = [
            archive[k] for k in ("time_s", "phi_rel", "homogenized_q_W_m3")
        ]
        r, z = [100 * archive[k] for k in ("r_edges_m", "z_edges_m")]
    groups = sorted({int(row["group"]) for row in frames if row["fuel_center_est_K"]})
    grid = np.full((len(time), len(groups), 12), np.nan)
    group_index = {group: i for i, group in enumerate(groups)}
    frame_index = {value: i for i, value in enumerate(time)}
    for row in frames:
        if row["fuel_center_est_K"]:
            grid[
                frame_index[float(row["time_s"])],
                group_index[int(row["group"])],
                int(row["cell"]) - 1,
            ] = float(row["fuel_center_est_K"])
    if np.isnan(grid).any():
        raise ValueError("Temperature and R–Z frames must have identical timestamps.")

    fig = plt.figure(figsize=(10.4, 6.2), facecolor="white")
    axes = fig.add_gridspec(
        2, 3, top=0.82, bottom=0.14, left=0.075, right=0.96, hspace=0.64, wspace=0.55
    )
    top = [fig.add_subplot(axes[0, i]) for i in range(3)]
    thermal = fig.add_subplot(axes[1, 0])
    trend = fig.add_subplot(axes[1, 1:])
    fig.text(
        0.075,
        0.935,
        f"{label}  /  Sodium-density sensitivity",
        size=19,
        weight="bold",
        color="#17364a",
    )
    fig.text(
        0.075,
        0.89,
        "Fresh-core quasi-static two-group shapes · prescribed total power",
        size=10,
    )
    stamp = fig.text(0.075, 0.852, "", size=9, color=BLUE, weight="bold")
    fig.text(
        0.075,
        0.045,
        "Fuel centerline estimate uses the cell-average thermal solution. Reference screening only.",
        size=8,
        color="#4c5d69",
    )
    quantities = (phi[:, 0], phi[:, 1], heat / 1e6)
    heat_images = []
    for ax, all_frames, title, units, cmap in zip(
        top,
        quantities,
        ("Group 1 shape", "Group 2 shape", "Volumetric heat source"),
        ("relative", "relative", "MW/m³"),
        ("viridis", "viridis", "magma"),
        strict=True,
    ):
        color = ax.pcolormesh(
            r, z, all_frames[0].T, vmin=0, vmax=all_frames.max(), cmap=cmap
        )
        ax.set(title=title, xlabel="r [cm]", ylabel="z [cm]")
        fig.colorbar(color, ax=ax, pad=0.03, label=units)
        heat_images.append(color)
    thermal_image = thermal.pcolormesh(
        np.arange(len(groups) + 1),
        np.arange(13) + 0.5,
        grid[0].T,
        cmap="inferno",
        vmin=600,
        vmax=max(900, np.ceil(peak_temperature / 25) * 25),
    )
    thermal.set(
        title="Fuel center estimate",
        xlabel="Fueled group IDs",
        ylabel="Active axial cell",
    )
    ticks = np.arange(0, len(groups), 4)
    thermal.set_xticks(ticks + 0.5, [groups[i] for i in ticks], fontsize=8)
    fig.colorbar(thermal_image, ax=thermal, pad=0.03, label="K")
    (spot,) = thermal.plot([], [], "o", mfc="none", mec="#60e8ff", mew=1.8, ms=6)

    for key, name, color in (
        ("fuel_center_est_K", "Fuel center estimate", RED),
        ("driver_clad_K", "Driver clad node", BLUE),
        ("bulk_K", "Peak bulk sodium", TEAL),
    ):
        trend.plot(
            full_t, [float(row[key]) for row in history], color=color, label=name
        )
    trend.axhline(
        1156, color=TEAL, lw=0.9, ls=":", label="Na boiling at 1 atm (reference)"
    )
    trend.axvline(peak_time, color=RED, lw=0.8, ls="--")
    trend.scatter(peak_time, peak_temperature, color=RED, s=24, zorder=4)
    trend.set(
        xlabel="Time [s]",
        ylabel="Temperature [K]",
        xlim=(0, full_t[-1]),
        title=f"Full-step fuel peak   {peak_temperature:.1f} K  at  {peak_time:g} s",
    )
    trend.legend(fontsize=7, ncol=2, loc="best", frameon=False)
    trend.grid(alpha=0.18)
    cursor = trend.axvline(0, color="#223d50", alpha=0.6, lw=1.0)
    for ax in [*top, thermal, trend]:
        ax.tick_params(labelsize=8)
        ax.title.set_fontsize(10.5)
        ax.xaxis.label.set_size(8)
        ax.yaxis.label.set_size(8)

    def update(i):
        for picture, field in zip(heat_images, quantities, strict=True):
            picture.set_array(field[i].T.ravel())
        thermal_image.set_array(grid[i].T.ravel())
        hot_group, hot_z = np.unravel_index(np.argmax(grid[i]), grid[i].shape)
        spot.set_data([hot_group + 0.5], [hot_z + 1])
        cursor.set_xdata([time[i], time[i]])
        stamp.set_text(
            f"t = {time[i]:g} s  |  frame peak = {grid[i].max():.1f} K, group {groups[hot_group]}"
        )

    update(int(np.argmin(np.abs(time - peak_time))))
    fig.savefig(directory / "overview.png", dpi=180)
    if animate:
        FuncAnimation(fig, update, frames=len(time), interval=125, repeat=True).save(
            directory / "transient.gif", writer=PillowWriter(fps=8), dpi=80
        )
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "directory", type=Path, help="parent directory of SHRT17 and SHRT45R"
    )
    parser.add_argument("--static", action="store_true", help="omit GIF export")
    args = parser.parse_args()
    for case, name in (("SHRT17", "SHRT-17"), ("SHRT45R", "SHRT-45R")):
        render(args.directory / case, name, not args.static)


if __name__ == "__main__":
    main()
