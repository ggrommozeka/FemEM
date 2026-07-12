"""Plot propagation constant gamma/k0 and port impedance Zpv for WR90.

Reads numerical and analytical results from a CSV file and:
  1) gamma/k0 for all computed modes (cut-off or propagating).
  2) Port impedance Zpv for the fundamental TE10 mode.
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pathlib import Path


def read_results(csv_path):
    """Read mode results from CSV file into a DataFrame."""
    return pd.read_csv(csv_path)


def prepare_data(df):
    """Compute gamma/k0 from alpha, beta and free-space wavenumber k0.

    Cut-off:  gamma/k0 = -alpha/k0  (negative)
    Propagating: gamma/k0 =  beta/k0  (positive)
    """
    c0 = 299792458.0
    df = df.copy()
    df["k0"] = 2.0 * np.pi * df["freq_GHz"] * 1e9 / c0
    df["gamma_k0_num"] = np.where(
        df["alpha"] > 0,
        -df["alpha"] / df["k0"],
        df["beta"] / df["k0"],
    )
    df["kc2_ana_arr"] = df["kc2_ana"]
    df["gamma_k0_ana"] = np.where(
        df["kc2_ana_arr"] > df["k0"]**2,
        -np.sqrt(df["kc2_ana_arr"] - df["k0"]**2) / df["k0"],
        np.sqrt(df["k0"]**2 - df["kc2_ana_arr"]) / df["k0"],
    )
    return df


def plot_gamma_k0(df, output_path=None):
    """Plot normalized propagation constant for all modes."""
    fig, ax = plt.subplots(figsize=(10, 6))

    cmap = plt.cm.tab10
    sorted_modes = sorted(df["mode"].unique())

    for i, mode in enumerate(sorted_modes):
        color = cmap(i % 10)
        d = df[df["mode"] == mode]

        ax.plot(
            d["freq_GHz"],
            d["gamma_k0_ana"],
            color=color,
            linestyle="-",
            linewidth=2,
            label=f"Mode {mode} analytical",
        )
        ax.plot(
            d["freq_GHz"],
            d["gamma_k0_num"],
            color=color,
            linestyle="--",
            linewidth=1.5,
            marker="o",
            markersize=3,
            label=f"Mode {mode} numerical",
        )

    ax.set_xlabel("Frequency (GHz)", fontsize=12)
    ax.set_ylabel(r"$\gamma / k_0$", fontsize=14)
    ax.set_title(
        "Normalized propagation constant for WR90 waveguide (lossless)",
        fontsize=13,
    )
    ax.legend(fontsize=9, loc="center left", bbox_to_anchor=(1.02, 0.5))
    ax.grid(True, alpha=0.3)

    freq_min = df["freq_GHz"].min()
    freq_max = df["freq_GHz"].max()
    margin = (freq_max - freq_min) * 0.02
    ax.set_xlim(freq_min - margin, freq_max + margin)

    plt.tight_layout()

    if output_path:
        fig.savefig(output_path, dpi=150, bbox_inches="tight")
        print(f"Saved plot to {output_path}")

    plt.close(fig)


def plot_impedance(df, output_path=None):
    """Plot port impedance Zpv for the fundamental TE10 mode vs frequency."""
    fig, ax = plt.subplots(figsize=(10, 6))

    d = df[df["mode"] == 0].copy()

    ax.plot(
        d["freq_GHz"],
        d["Zpv_ana"],
        color="red",
        linestyle="-",
        linewidth=2,
        label=r"$Z_{pv}^{ana} = 2b/a \cdot Z_{TE}$",
    )
    ax.plot(
        d["freq_GHz"],
        d["Zpv_real"],
        color="blue",
        linestyle="--",
        linewidth=1.5,
        marker="o",
        markersize=3,
        label=r"$Z_{pv}^{num}$ (real)",
    )
    ax.plot(
        d["freq_GHz"],
        d["Zpv_imag"],
        color="gray",
        linestyle=":",
        linewidth=1,
        label=r"$Z_{pv}^{num}$ (imag)",
    )

    ax.set_xlabel("Frequency (GHz)", fontsize=12)
    ax.set_ylabel("Port Impedance Zpv (Ω)", fontsize=12)
    ax.set_title("Port Impedance for WR90 waveguide TE10 mode", fontsize=13)
    ax.legend(fontsize=10)
    ax.grid(True, alpha=0.3)
    plt.tight_layout()

    if output_path:
        fig.savefig(output_path, dpi=150, bbox_inches="tight")
        print(f"Saved plot to {output_path}")

    plt.close(fig)


def main():
    import sys

    if len(sys.argv) > 1:
        csv_path = sys.argv[1]
    else:
        csv_path = (
            Path(__file__).resolve().parent.parent
            / "build"
            / "WR90_lossless_results.csv"
        )

    df = read_results(csv_path)
    df = prepare_data(df)

    base = Path(csv_path).parent
    plot_gamma_k0(df, base / "WR90_gamma_k0.png")
    plot_impedance(df, base / "WR90_Zpv.png")


if __name__ == "__main__":
    main()
