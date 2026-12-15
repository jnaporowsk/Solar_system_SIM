"""Creates an animated GIF of the planets' motion (GitHub shows GIFs in README files).

Usage: python scripts/animate.py [results_directory] [output_file]
       default: output/rk4 -> output/animation_rk4.gif

Example: python scripts/animate.py output/euler   (shows how explicit Euler makes the orbits spiral outwards)
Requires: matplotlib (pip install matplotlib); GIFs are written with Pillow, which is installed together with matplotlib.
"""

import csv
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

SNAPSHOTS_PER_FRAME = 3  # trajectory.csv has a snapshot every 5 days -> one frame every 15 days
FRAMES_PER_SECOND = 20
TRAIL_LENGTH = 8         # number of frames shown as the bright trail behind each planet
PANELS = [(6.0, "Sun to Jupiter"), (1.7, "Inner planets")]  # half-width of the panel in AU, title
BODY_COLORS = {"Sun": "yellow", "Mercury": "darkgray", "Venus": "wheat", "Earth": "deepskyblue", "Mars": "orangered",
               "Jupiter": "sandybrown", "Saturn": "khaki", "Uranus": "paleturquoise", "Neptune": "royalblue"}


def read_trajectory(path):
    times = []
    tracks = defaultdict(lambda: ([], []))
    with open(path, newline="", encoding="utf-8") as file:
        for row in csv.DictReader(file):
            time = float(row["time_days"])
            if not times or times[-1] != time:
                times.append(time)
            xs, ys = tracks[row["body"]]
            xs.append(float(row["x_au"]))
            ys.append(float(row["y_au"]))
    return times, tracks


def main():
    results_directory = Path(sys.argv[1] if len(sys.argv) > 1 else "output/rk4")
    output_file = Path(sys.argv[2] if len(sys.argv) > 2 else f"output/animation_{results_directory.name}.gif")
    trajectory_path = results_directory / "trajectory.csv"
    if not trajectory_path.exists():
        sys.exit(f"'{trajectory_path}' not found - run nbody_sim first")

    times, tracks = read_trajectory(trajectory_path)
    frame_indices = list(range(0, len(times), SNAPSHOTS_PER_FRAME))

    plt.style.use("dark_background")
    figure, axes = plt.subplots(1, len(PANELS), figsize=(10, 5), dpi=70)
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]

    artists = []  # (trail line, point, xs, ys) for every body in every panel
    for axis, (limit, title) in zip(axes, PANELS):
        axis.set_xlim(-limit, limit)
        axis.set_ylim(-limit, limit)
        axis.set_aspect("equal")
        axis.set_title(title)
        axis.set_xlabel("x [AU]")
        axis.tick_params(labelsize=8)
        for index, (name, (xs, ys)) in enumerate(tracks.items()):
            color = BODY_COLORS.get(name, colors[index % len(colors)])  # bodies from other files get default colors
            axis.plot(xs, ys, color=color, linewidth=0.5, alpha=0.3)  # whole path, drawn once as the background
            trail, = axis.plot([], [], color=color, linewidth=1.5)    # recent part of the path
            point, = axis.plot([], [], "o", color=color, markersize=8 if name == "Sun" else 4, label=name)
            artists.append((trail, point, xs, ys))
    axes[0].set_ylabel("y [AU]")
    axes[0].legend(fontsize=7, loc="upper right", framealpha=0.3)
    time_label = figure.text(0.5, 0.02, "", ha="center")
    figure.tight_layout(rect=(0, 0.04, 1, 1))

    def update(frame_number):
        snapshot = frame_indices[frame_number]
        trail_start = max(0, snapshot - TRAIL_LENGTH * SNAPSHOTS_PER_FRAME)
        for trail, point, xs, ys in artists:
            trail.set_data(xs[trail_start:snapshot + 1], ys[trail_start:snapshot + 1])
            point.set_data([xs[snapshot]], [ys[snapshot]])
        time_label.set_text(f"{results_directory.name}:  {times[snapshot] / 365.25:5.2f} years")
        return []

    animation = FuncAnimation(figure, update, frames=len(frame_indices))
    output_file.parent.mkdir(parents=True, exist_ok=True)
    animation.save(output_file, writer=PillowWriter(fps=FRAMES_PER_SECOND))
    print(f"saved {output_file} ({len(frame_indices)} frames, {output_file.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()