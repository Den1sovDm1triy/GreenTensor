"""Plot the relative permittivity and angle-resolved scattering from wave_scattering.py."""

import argparse
import csv
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, MultipleLocator

from verify_profile import profile_index
from wave_scattering import summarize


HERE = Path(__file__).resolve().parent
BLUE, ORANGE = "#175681", "#ab4c14"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, default=HERE / "pattern.csv")
    parser.add_argument("--output", type=Path, default=HERE / "results.png")
    args = parser.parse_args()
    with args.csv.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    theta = np.array([float(row["theta_deg"]) for row in rows])
    mean = np.array([float(row["mean"]) for row in rows])
    if (len(theta) < 3 or theta[0] != 0 or theta[-1] != 180
            or not np.all(np.diff(theta) > 0) or not np.all(np.isfinite(mean))
            or not np.all(mean > 0)):
        parser.error("Expected positive finite intensities on an increasing 0–180 degree grid.")
    peak_angle, side_angle, side_level, _ = summarize(theta, mean, 90)
    db = 10 * np.log10(mean / np.max(mean))
    if abs(side_angle - 90) > 10:
        parser.error("No local peak within 10 degrees of 90.")

    fig, panels = plt.subplots(1, 3, figsize=(13.2, 4.65), constrained_layout=True)
    for ax in panels:
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dce4e8", linewidth=0.8)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=9)

    ax = panels[0]
    x = np.geomspace(0.0001, 1, 400)
    eps = [profile_index(r, 90)**2 for r in x]
    ax.plot(x, eps, color=BLUE, lw=2, label="Непрерывный профиль")
    # Published relative permittivities rounded to two decimals, Table 32.
    ax.stairs([5.00, 2.72, 1.79, 1.22], [0, .25, .50, .75, 1],
              baseline=None, color=ORANGE, lw=2.2, label="Табл. 32 (округление)")
    ax.set_yscale("log")
    ax.set(xlim=(0, 1), ylim=(0.9, 100), xlabel="Нормированный радиус  $r/a$",
           ylabel="Относительная проницаемость  $\\varepsilon_r=n^2$")
    ax.yaxis.set_major_locator(FixedLocator([1, 2, 5, 10, 20, 50, 100]))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
    ax.xaxis.set_major_locator(MultipleLocator(0.25))
    ax.set_title("Профиль для поворота на 90°", fontsize=13, loc="left")
    ax.legend(loc="upper right", frameon=False, fontsize=9)

    for ax in panels[1:]:
        ax.plot(theta, db, color=BLUE, lw=1.6)
        ax.set(xlabel="Угол рассеяния  $\\theta$, град",
               ylabel="Среднее по поляризациям, дБ от максимума")
    full, zoom = panels[1:]
    full.set_title("Полная диаграмма", fontsize=13, loc="left")
    full.set_xlim(-2, 182)
    full.xaxis.set_major_locator(MultipleLocator(30))
    full.axvspan(80, 100, color=BLUE, alpha=0.08)
    full.plot(peak_angle, 0, "o", color=ORANGE, ms=5)
    full.annotate(f"Глобальный максимум\n{peak_angle:g}°  ·  0 дБ",
                  (peak_angle, 0), xytext=(12, -6),
                  textcoords="offset points", va="top", fontsize=9, color=ORANGE)

    zoom.set_title("Окрестность заданного угла", fontsize=13, loc="left")
    window = (theta >= 80) & (theta <= 100)
    lo, hi = min(db[window]), max(db[window])
    pad = max(0.8, (hi - lo) * 0.18)
    zoom.set(xlim=(80, 100), ylim=(lo - pad, hi + pad * 2))
    zoom.xaxis.set_major_locator(MultipleLocator(5))
    zoom.axvline(90, color="#6b7780", linestyle="--", linewidth=1)
    zoom.plot(side_angle, side_level, "o", color=ORANGE, ms=5)
    zoom.annotate(f"Локальный максимум\n{side_angle:.2f}°  ·  {side_level:.2f} дБ",
                  (side_angle, side_level), xytext=(0, 10), ha="center",
                  textcoords="offset points", fontsize=9, color=ORANGE,
                  bbox=dict(facecolor="white", edgecolor="none", pad=2))
    fig.savefig(args.output, dpi=160, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
