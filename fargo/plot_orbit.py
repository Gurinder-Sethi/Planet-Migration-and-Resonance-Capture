import sys
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np


def load_orbit(path: Path):
    data = np.loadtxt(path)
    t_orbits = data[:, 0] / (2.0 * np.pi)
    e = data[:, 1]
    a = data[:, 2]
    return t_orbits, e, a


def measure_tau_a(t_orbits, a, frac_start=0.5):
    i0 = int(frac_start * len(t_orbits))
    slope, _ = np.polyfit(t_orbits[i0:], np.log(a[i0:]), 1)
    tau_a_orbits = -1.0 / slope if slope != 0 else np.inf
    return tau_a_orbits, slope


def main():
    jup_file = Path(sys.argv[1]).expanduser() if len(sys.argv) > 1 else Path("~/fargo3d/outputs/fargo_jup_mig/orbit0.dat").expanduser()
    light_file = Path(sys.argv[2]).expanduser() if len(sys.argv) > 2 else Path("~/fargo3d/outputs/fargo_light_mig/orbit0.dat").expanduser()
    save_path = Path("figures/fargo_migration.png")

    fig, axes = plt.subplots(2, 1, figsize=(8.5, 6.0), sharex=True)

    for label, path in [("Jupiter ($m = 10^{-3}$)", jup_file), ("Light planet ($m = 3\\times 10^{-5}$)", light_file)]:
        if not path.exists():
            print(f"Skipping missing file: {path}")
            continue
        t_orb, e, a = load_orbit(path)
        tau_a, _ = measure_tau_a(t_orb, a)
        print(f"{label:<36} | a_final = {a[-1]:.4f} | tau_a (2nd half) = {tau_a:,.1f} orbits")

        axes[0].plot(t_orb, a, label=f"{label} ($\\tau_a \\approx {tau_a:,.0f}$ orb)")
        axes[1].plot(t_orb, e, label=label)

    axes[0].set_ylabel("Semimajor axis $a$ ($r_0$)")
    axes[0].set_title("FARGO3D Planet Migration: Gas-Driven $a(t)$ and $e(t)$")
    axes[0].legend()
    axes[0].grid(alpha=0.3)

    axes[1].set_ylabel("Eccentricity $e$")
    axes[1].set_xlabel("Time (initial orbits)")
    axes[1].grid(alpha=0.3)

    fig.tight_layout()
    save_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(save_path, dpi=150)
    print(f"Saved {save_path}")


if __name__ == "__main__":
    main()