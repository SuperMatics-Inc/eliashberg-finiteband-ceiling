import os
from math import pi, sqrt
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


HERE = Path(__file__).resolve().parent
BLUE = "#0072B2"
ORANGE = "#E69F00"
INK = "#24323D"
SOURCE_DATE_EPOCH = "1795952141"

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 11,
        "axes.labelcolor": INK,
        "text.color": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)


def main() -> None:
    # Round the self-consistent coefficient up to preserve the upper bound.
    coefficient_self_consistent = 0.18272625
    coefficient_imaginary_only = 1 / (pi * sqrt(2))
    scale = [i * 250 / 500 for i in range(501)]

    fig, ax = plt.subplots(figsize=(7.5, 5.0), layout="constrained")
    ax.plot(
        scale,
        [coefficient_self_consistent * value for value in scale],
        color=BLUE,
        linewidth=2.7,
        label="Both normal equations: 0.18272625 (rounded up)",
    )
    ax.plot(
        scale,
        [coefficient_imaginary_only * value for value in scale],
        color=ORANGE,
        linewidth=2.7,
        label=r"Imaginary equation only: $1/(\pi\sqrt{2})$",
    )
    ax.set_xlim(0, 250)
    ax.set_ylim(0, 62)
    ax.set_xticks([0, 50, 100, 150, 200, 250])
    ax.set_yticks([0, 10, 20, 30, 40, 50, 60])
    ax.set_xlabel(r"Normalized phonon scale $\sqrt{N_{\max}J}$ (meV)", labelpad=9)
    ax.set_ylabel(r"Linear onset scale $k_B T_{\rm lin}$ (meV)", labelpad=9)
    ax.set_title("Upper bounds on linear onset", loc="left", pad=12, weight="bold")
    ax.text(
        0.98,
        0.06,
        "Strict at positive scales. Not measurements.",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        color=INK,
        fontsize=9,
    )
    ax.grid(axis="y", color="#D7DEE5", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, loc="upper left", handlelength=2.8)

    fig.savefig(HERE / "finiteband-ceilings.png", dpi=160, facecolor="white")
    fig.savefig(HERE / "finiteband-ceilings.pdf", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    os.environ["SOURCE_DATE_EPOCH"] = SOURCE_DATE_EPOCH
    main()
