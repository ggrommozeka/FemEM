"""Plot S-parameters vs frequency for WR90 rectangular waveguide.

Reads CSV from the S-parameter sweep test and produces:
  1) WR90_S11_S21_mag.png  — |S11| and |S21| vs frequency
  2) WR90_S11_S21_phase.png — phase of S11 and S21 vs frequency
  3) WR90_S_matrix_full.png — 2x2 subplot with all four S-parameter magnitudes
  4) WR90_port_gamma.png — port-mode attenuation and phase constants
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pathlib import Path


def read_results(csv_path):
    df = pd.read_csv(csv_path)
    for col in ["S11", "S12", "S21", "S22"]:
        df[col] = df[f"{col}_real"] + 1j * df[f"{col}_imag"]
    return df


def plot_magnitudes(df, output_path=None):
    fig, ax = plt.subplots(figsize=(10, 6))

    ax.plot(df["freq_GHz"], np.abs(df["S11"]),
            color="red", linestyle="-", linewidth=2, label=r"$|S_{11}|$")
    ax.plot(df["freq_GHz"], np.abs(df["S21"]),
            color="blue", linestyle="--", linewidth=2, label=r"$|S_{21}|$")
    ax.plot(df["freq_GHz"], np.abs(df["S12"]),
            color="green", linestyle=":", linewidth=1.5, label=r"$|S_{12}|$")
    ax.plot(df["freq_GHz"], np.abs(df["S22"]),
            color="orange", linestyle="-.", linewidth=1.5, label=r"$|S_{22}|$")

    ax.set_xlabel("Frequency (GHz)", fontsize=12)
    ax.set_ylabel("Magnitude", fontsize=12)
    ax.set_title("S-parameters magnitude for WR90 waveguide TE10 mode", fontsize=13)
    ax.legend(fontsize=10)
    ax.grid(True, alpha=0.3)
    plt.tight_layout()

    if output_path:
        fig.savefig(output_path, dpi=150, bbox_inches="tight")
        print(f"Saved plot to {output_path}")

    plt.close(fig)


def plot_phase(df, output_path=None):
    fig, ax = plt.subplots(figsize=(10, 6))

    ax.plot(df["freq_GHz"], np.angle(df["S11"]),
            color="red", linestyle="-", linewidth=2, label=r"$\angle S_{11}$")
    ax.plot(df["freq_GHz"], np.angle(df["S21"]),
            color="blue", linestyle="--", linewidth=2, label=r"$\angle S_{21}$")

    ax.set_xlabel("Frequency (GHz)", fontsize=12)
    ax.set_ylabel("Phase (rad)", fontsize=12)
    ax.set_title("S-parameters phase for WR90 waveguide TE10 mode", fontsize=13)
    ax.legend(fontsize=10)
    ax.grid(True, alpha=0.3)
    plt.tight_layout()

    if output_path:
        fig.savefig(output_path, dpi=150, bbox_inches="tight")
        print(f"Saved plot to {output_path}")

    plt.close(fig)


def plot_full_matrix(df, output_path=None):
    fig, axes = plt.subplots(2, 2, figsize=(10, 8))

    titles = [
        (r"$|S_{11}|$", "S11"),
        (r"$|S_{12}|$", "S12"),
        (r"$|S_{21}|$", "S21"),
        (r"$|S_{22}|$", "S22"),
    ]
    colors = ["red", "green", "blue", "orange"]

    for idx, (label, col) in enumerate(titles):
        row, col_idx = divmod(idx, 2)
        ax = axes[row][col_idx]
        ax.plot(
            df["freq_GHz"], np.abs(df[col]),
            color=colors[idx], linewidth=2,
        )
        ax.set_xlabel("Frequency (GHz)", fontsize=10)
        ax.set_ylabel("Magnitude", fontsize=10)
        ax.set_title(label, fontsize=12)
        ax.grid(True, alpha=0.3)

    plt.tight_layout()

    if output_path:
        fig.savefig(output_path, dpi=150, bbox_inches="tight")
        print(f"Saved plot to {output_path}")

    plt.close(fig)


def plot_port_gamma(df, output_path=None):
    if not {"alpha1", "alpha2", "beta1", "beta2"}.issubset(df.columns):
        return

    fig, axes = plt.subplots(2, 1, figsize=(10, 8), sharex=True)
    axes[0].plot(df["freq_GHz"], df["alpha1"], linewidth=2,
                 label=r"$\alpha_1$")
    axes[0].plot(df["freq_GHz"], df["alpha2"], linestyle="--",
                 linewidth=2, label=r"$\alpha_2$")
    axes[0].set_ylabel(r"Attenuation $\alpha$ (1/m)")
    axes[0].legend()
    axes[0].grid(True, alpha=0.3)

    axes[1].plot(df["freq_GHz"], df["beta1"], linewidth=2,
                 label=r"$\beta_1$")
    axes[1].plot(df["freq_GHz"], df["beta2"], linestyle="--",
                 linewidth=2, label=r"$\beta_2$")
    axes[1].set_xlabel("Frequency (GHz)")
    axes[1].set_ylabel(r"Phase constant $\beta$ (rad/m)")
    axes[1].legend()
    axes[1].grid(True, alpha=0.3)
    fig.suptitle("Complex port-mode propagation constant")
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
            / "WR90_sparam_results.csv"
        )

    df = read_results(csv_path)
    base = Path(csv_path).parent

    plot_magnitudes(df, base / "WR90_S11_S21_mag.png")
    plot_phase(df, base / "WR90_S11_S21_phase.png")
    plot_full_matrix(df, base / "WR90_S_matrix_full.png")
    plot_port_gamma(df, base / "WR90_port_gamma.png")


if __name__ == "__main__":
    main()
