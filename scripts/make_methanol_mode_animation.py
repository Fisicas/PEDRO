"""Render the documented methanol normal mode from its archived Gaussian Hessian."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from PIL import Image

from pedro import Options, analyze, coordinates
from pedro.constants import BOHR_TO_ANG


ROOT = Path(__file__).resolve().parents[1]
METHANOL = ROOT / "validation" / "published" / "jamroz2013_methanol" / "methanol.log"
MODE = 6
Q_AMPLITUDE = 0.78  # bohr sqrt(u), chosen for display
FRAME_COUNT = 40
FRAME_DELAY_MS = 80
INK, MUTED, GRID = "#24292f", "#57606a", "#d0d7de"
TEAL, AMBER = "#0a7479", "#a86513"
ATOM_COLORS = ["#374b59", "#bf802b", "#bf802b", "#b0bdc6", "#1b8a8f", "#b0bdc6"]
ATOM_LABELS = ["C₁", "H₂", "H₃", "H₄", "O₅", "H₆"]
ATOM_SIZES = [570, 310, 310, 285, 520, 285]
LABEL_OFFSETS = np.array([[.23, .20], [-.08, .22], [-.08, -.23], [-.20, .11], [.03, .23], [.21, -.12]])


def mode_data():
    result = analyze(METHANOL, Options(screen=False))
    freq = result.modes.freqs[MODE - 1]
    if abs(freq - 1480.457) > 0.01 or result.job.elements != ["C", "H", "H", "H", "O", "H"]:
        raise ValueError("The input does not match the documented methanol mode and atom numbering")
    xyz = result.job.xyz_bohr
    co = coordinates.Primitive("stretch", (0, 4))
    hch = coordinates.Primitive("bend", (1, 0, 2))
    cart_mode = result.modes.Lx[:, MODE - 1]
    stretch, bend = (coordinates.b_row(primitive, xyz) @ cart_mode for primitive in (co, hch))
    amplitude = np.copysign(Q_AMPLITUDE, stretch)
    stretch_ang = amplitude * stretch * BOHR_TO_ANG
    bend_deg = np.rad2deg(amplitude * bend)
    if stretch_ang <= 0 or bend_deg <= 0:
        raise ValueError("The selected coordinates should open in phase in this mode")
    print(f"{METHANOL.relative_to(ROOT).as_posix()} SHA-256 {result.job.sha256}")
    print(f"Mode {MODE} at {freq:.6f} cm^-1, display amplitude {Q_AMPLITUDE:g} bohr sqrt(u)")
    print(f"Linearized amplitudes: C1-O5 {stretch_ang:+.6f} angstrom; H2-C1-H3 {bend_deg:+.6f} degrees")

    # Fixed orthographic projection with C–O pointing right and H2 above H3.
    right = xyz[4] - xyz[0]
    right /= np.linalg.norm(right)
    up = xyz[1] - xyz[2]
    up -= (up @ right) * right
    up /= np.linalg.norm(up)
    projection = np.column_stack([right, up]) * BOHR_TO_ANG
    equilibrium = (xyz - xyz[0]) @ projection
    movement = amplitude * cart_mode.reshape(-1, 3) @ projection
    bonds = coordinates.infer_bonds(result.job.elements, xyz)
    return freq, equilibrium, movement, (stretch_ang, bend_deg), bonds


def trace_panel(fig, y, title, color, amplitude, decimals, show_phase=False):
    ax = fig.add_axes([0.603, y, 0.345, 0.22])
    phase = np.linspace(0, 1, 241)
    ax.axhline(0, color=GRID, linewidth=0.8)
    ax.plot(phase, amplitude * np.cos(2 * np.pi * phase), color=color, linewidth=2.2)
    cursor = ax.axvline(0, color=MUTED, linewidth=0.9, linestyle=(0, (2, 3)))
    marker, = ax.plot([0], [amplitude], marker="o", markersize=6, color=color, linestyle="none")
    ax.set_title(title, x=0, ha="left", color=color, fontsize=13, fontweight="bold", pad=7)
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(-1.25 * amplitude, 1.25 * amplitude)
    ax.set_yticks([-amplitude, 0, amplitude], [f"−{amplitude:.{decimals}f}", "0", f"+{amplitude:.{decimals}f}"])
    ax.set_xticks([0, .25, .5, .75, 1], ["0", "¼", "½", "¾", "1"] if show_phase else [""] * 5)
    ax.tick_params(axis="both", labelsize=10, colors=MUTED, length=0, pad=4)
    ax.spines[:].set_visible(False)
    if show_phase:
        ax.set_xlabel("Cycle phase", color=MUTED, fontsize=10, labelpad=6)
    return cursor, marker


def create_frames():
    freq, equilibrium, movement, amplitudes, bonds = mode_data()
    fig = Figure(figsize=(8.6, 4.45), dpi=100, facecolor="white")
    canvas = FigureCanvasAgg(fig)
    molecule = fig.add_axes([0.035, 0.14, 0.466, 0.65])
    molecule.set_aspect("equal", adjustable="box")
    molecule.set_xlim(-1.08, 2.16)
    molecule.set_ylim(-1.27, 1.26)
    molecule.set_axis_off()
    fig.text(0.043, 0.91, f"Methanol mode {MODE} at {freq:.2f} cm⁻¹", fontsize=18, color=INK,
             fontweight="bold")
    fig.text(0.043, 0.84, "Dashed outlines mark the equilibrium geometry", fontsize=10.5, color=MUTED)
    fig.text(0.555, 0.84, "Linearized displacements", fontsize=10.5, color=MUTED)
    fig.text(0.043, 0.04, "Motion slowed and amplified for display.", fontsize=10.5, color=MUTED)

    for i, j in bonds:
        molecule.plot(*equilibrium[[i, j]].T, color=GRID, linewidth=1.4, linestyle=(0, (3, 3)), zorder=1)
    molecule.scatter(*equilibrium.T, s=ATOM_SIZES, facecolors="none", edgecolors="#8c959f", linewidths=1.1,
                     linestyles=(0, (3, 3)), zorder=3)

    moving_bonds = []
    for i, j in bonds:
        color = {(0, 4): TEAL, (0, 1): AMBER, (0, 2): AMBER}.get((i, j), "#8797a3")
        bond, = molecule.plot([], [], color=color, linewidth=3.2, solid_capstyle="round", zorder=2)
        moving_bonds.append(bond)
    atoms = molecule.scatter(*equilibrium.T, s=ATOM_SIZES, c=ATOM_COLORS, edgecolors="white", linewidths=1.1,
                             zorder=4)
    labels = [molecule.text(0, 0, label, fontsize=12, color=INK, fontweight="bold", ha="center", va="center",
                            zorder=5) for label in ATOM_LABELS]
    stretch = trace_panel(fig, 0.535, "C₁–O₅ stretch (Å)", TEAL, amplitudes[0], 3)
    bend = trace_panel(fig, 0.205, "H₂–C₁–H₃ bend (°)", AMBER, amplitudes[1], 2, show_phase=True)

    for frame in range(FRAME_COUNT):
        phase = frame / FRAME_COUNT
        q = np.cos(2 * np.pi * phase)
        positions = equilibrium + movement * q
        atoms.set_offsets(positions)
        for artists, (i, j) in zip(moving_bonds, bonds):
            artists.set_data(*positions[[i, j]].T)
        for label, position in zip(labels, positions + LABEL_OFFSETS):
            label.set_position(position)
        for (cursor, marker), amp in zip((stretch, bend), amplitudes):
            cursor.set_xdata([phase, phase])
            marker.set_data([phase], [amp * q])
        canvas.draw()
        yield Image.fromarray(np.asarray(canvas.buffer_rgba())).convert("RGB")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, required=True)
    out = parser.parse_args().out_dir
    out.mkdir(parents=True, exist_ok=True)
    gif_path, still_path = (out / f"methanol-mode-6.{extension}" for extension in ("gif", "png"))
    if gif_path.exists() or still_path.exists():
        parser.error("Use an output folder without existing methanol-mode-6 images.")
    frames = list(create_frames())
    palette = frames[0].quantize(colors=96)
    indexed = [frame.quantize(palette=palette, dither=Image.Dither.NONE) for frame in frames]
    with gif_path.open("xb") as gif:
        indexed[0].save(gif, format="GIF", save_all=True, append_images=indexed[1:], duration=FRAME_DELAY_MS,
                        loop=0, optimize=True)
    with still_path.open("xb") as still:
        frames[0].save(still, format="PNG", optimize=True)


if __name__ == "__main__":
    main()
