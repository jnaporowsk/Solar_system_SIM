"""Plots the results of nbody_sim.

Usage: python scripts/plot.py [output_directory]     (default: output)

The program saves results of every integrator in output/<integrator>/.
This script creates in the output directory:
  energy.png                    - relative energy error in time, all integrators on one plot
  trajectories_<integrator>.png - orbits in the XY plane: whole system and the inner planets
Requires: matplotlib (pip install matplotlib)
"""

import csv
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # no window needed, the plots are saved to files
import matplotlib.pyplot as plt

INNER_REGION_AU = 2.0


def read_trajectory(path):
    tracks = defaultdict(lambda: ([], []))
    with open(path, newline="", encoding="utf-8") as file:
        for row in csv.DictReader(file):
            xs, ys = tracks[row["body"]]
            xs.append(float(row["x_au"]))
            ys.append(float(row["y_au"]))
    return tracks


def read_energy(path):
    years, errors = [], []
    with open(path, newline="", encoding="utf-8") as file:
        for row in csv.DictReader(file):
            years.append(float(row["time_days"]) / 365.25)
            errors.append(abs(float(row["relative_error"])))
    return years, errors


def draw_orbits(axis, tracks, title, limit=None):
    for name, (xs, ys) in tracks.items():
        line, = axis.plot(xs, ys, linewidth=0.7, label=name)
        axis.plot(xs[-1], ys[-1], "o", markersize=3, color=line.get_color())  # final position
    axis.set_aspect("equal")
    axis.set_xlabel("x [AU]")
    axis.set_ylabel("y [AU]")
    axis.set_title(title)
    axis.grid(alpha=0.3)
    if limit is not None:
        axis.set_xlim(-limit, limit)
        axis.set_ylim(-limit, limit)


def plot_trajectories(directory, output_directory):
    tracks = read_trajectory(directory / "trajectory.csv")
    figure, (whole, inner) = plt.subplots(1, 2, figsize=(14, 7))
    draw_orbits(whole, tracks, f"{directory.name}: whole system")
    draw_orbits(inner, tracks, f"{directory.name}: inner planets", INNER_REGION_AU)
    whole.legend(fontsize=8, loc="upper right")
    figure.tight_layout()
    output = output_directory / f"trajectories_{directory.name}.png"
    figure.savefig(output, dpi=150)
    plt.close(figure)
    return output


def plot_energy(directories, output_directory):
    figure, axis = plt.subplots(figsize=(9, 5))
    for directory in directories:
        years, errors = read_energy(directory / "energy.csv")
        # the first sample (t = 0) has error exactly 0, which cannot be shown on a log scale
        axis.semilogy(years[1:], [max(error, 1e-17) for error in errors[1:]], linewidth=0.8, label=directory.name)
    axis.set_xlabel("time [years]")
    axis.set_ylabel("|relative energy error|")
    axis.set_title("Energy conservation")
    axis.grid(alpha=0.3, which="both")
    axis.legend()
    figure.tight_layout()
    output = output_directory / "energy.png"
    figure.savefig(output, dpi=150)
    plt.close(figure)
    return output


def main():
    output_directory = Path(sys.argv[1] if len(sys.argv) > 1 else "output")
    directories = sorted(path for path in output_directory.iterdir()
                         if (path / "trajectory.csv").exists() and (path / "energy.csv").exists()) \
        if output_directory.is_dir() else []
    if not directories:
        sys.exit(f"no results found in '{output_directory}' - run nbody_sim first")

    print(f"saved {plot_energy(directories, output_directory)}")
    for directory in directories:
        print(f"saved {plot_trajectories(directory, output_directory)}")


if __name__ == "__main__":
    main()