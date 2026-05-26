#!/usr/bin/env python3
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
plt.style.use("classic")
plt.rcParams["mathtext.fontset"] = "dejavusans"
plt.rcParams["font.size"] = 10
plt.rcParams["legend.fontsize"] = 8
plt.rcParams["lines.linewidth"] = 2

FNAME = "pos.txt"

def plot_position(time, pos, label=None, color=None):
    """Plot x-position or distance-like quantity from a pos object."""
    plt.plot(
        time,
        pos,
        label=label,
        c=color,
    )

    plt.xlabel("Time (fs)")
    plt.ylabel(r"Position ($\AA$)")
    plt.xlim(0, time[-1])
    plt.grid(True)


def make_distance(pos):
    """
    Convert two-atom position data into atom2 - atom1 x-direction distance.
    Keeps shape compatible with plotting: (ntime, 1, npol).
    """
    if pos.shape[1] < 2:
        raise ValueError("make_distance() requires at least two atoms.")
    rst = pos[:, 1, 0] - pos[:, 0, 0]
    return rst

def plot_distance_cases(cases, output, title=None):
    """
    cases: list of tuples
      [
        ("occ_spinless", "Spinless Calculation", "k"),
        ...
      ]
    """
    plt.figure(figsize=(4, 3))
    for directory, label, color in cases:
        data = np.loadtxt(f"{directory}/{FNAME}")
        time = data[:, 0]
        pos = make_distance(data[:, 1:].reshape(-1, 2, 3))
        plot_position(time, pos, label=label, color=color)

    plt.ylabel(r"Distance ($\AA$)")
    if title:
        plt.title(title)

    plt.legend(loc="upper left")
    plt.savefig(output, bbox_inches="tight", dpi=300)
    plt.clf()


def occ_non_pol():
    plot_distance_cases(
        cases=[
            ("occ_spinless", "Spinless Calculation", "k"),
            ("occ_ud_half", "Spin Polarized Calculation", "r"),
            ("occ_noncolin", "Spin-Orbit Coupling Calculation", "b"),
        ],
        output="occ_non_pol.png",
        title="Spin Non-polarized Configuration",
    )


def occ_pol():
    plot_distance_cases(
        cases=[
            ("occ_ud_half", "Spin Non-polarized Configuration", "r"),
            ("occ_lsda", "Spin Polarized Configuration", "g"),
        ],
        output="occ_pol.png",
        title="Spin Polarized Calculation",
    )


def occ_all():
    plot_distance_cases(
        cases=[
            ("occ_spinless", "Spinless Calculation", "k"),
            ("occ_ud_half", "Spin Polarized Calculation", "r"),
            ("occ_noncolin", "Spin-Orbit Coupling Calculation", "b"),
            ("occ_lsda", "Spin Polarized Configuration", "g"),
        ],
        output="occ_all.png",
    )


if __name__ == "__main__":
    occ_non_pol()
    occ_pol()
    occ_all()