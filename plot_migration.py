from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd
import sys

from src.analysis import orbital_elements, period_ratio, resonant_angles

def main():
    csv_path = sys.argv[1] if len(sys.argv) > 1 else "migration_raw.csv"
    q = float(sys.argv[2]) if len(sys.argv) > 2 else 2.86e-4 / 9.55e-4
    out_path = Path(sys.argv[3] if len(sys.argv) > 3 else "figures/migration.png")

    df = pd.read_csv(csv_path)
    t_kyr = df["t"].to_numpy() / 1e3

    m_jup = 9.55e-4
    m_sat = q * m_jup

    a1, e1, varpi1, lam1 = orbital_elements(df, 1, m_jup)
    a2, e2, varpi2, lam2 = orbital_elements(df, 2, m_sat)

    pratio = period_ratio(a1, a2)
    phi1, phi2 = resonant_angles(lam1, lam2, varpi1, varpi2)

    fig, axes = plt.subplots(3, 1, figsize=(9, 8), sharex=True)

    axes[0].plot(t_kyr, a1, label="Jupiter ($a_1$)")
    axes[0].plot(t_kyr, a2, label="Saturn ($a_2$)")
    axes[0].set_ylabel("Semimajor axis (AU)")
    axes[0].legend(loc="upper right")
    axes[0].grid(alpha=0.3)

    axes[1].plot(t_kyr, pratio, color="tab:green", label="$P_2 / P_1$")
    axes[1].axhline(2.0, color="k", linestyle="--", linewidth=1.0, label="2:1 (2.0)")
    axes[1].axhline(1.5, color="gray", linestyle="--", linewidth=1.0, label="3:2 (1.5)")
    axes[1].set_ylabel("Period ratio $P_2 / P_1$")
    axes[1].legend(loc="upper right")
    axes[1].grid(alpha=0.3)

    axes[2].plot(t_kyr, phi1, ".", markersize=2.5, label=r"$\phi_1 = 2\lambda_2 - \lambda_1 - \varpi_1$")
    axes[2].plot(t_kyr, phi2, ".", markersize=2.5, label=r"$\phi_2 = 2\lambda_2 - \lambda_1 - \varpi_2$")
    axes[2].set_ylabel("Resonant angle (deg)")
    axes[2].set_xlabel("Time (kyr)")
    axes[2].set_ylim(-180, 180)
    axes[2].set_yticks([-180, -90, 0, 90, 180])
    axes[2].legend(loc="upper right", markerscale=3)
    axes[2].grid(alpha=0.3)

    fig.tight_layout()

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    print(f"Saved {out_path}")

if __name__ == "__main__":
    main()