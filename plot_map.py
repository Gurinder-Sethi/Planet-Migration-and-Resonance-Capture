from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

from src.analysis import classify_run

TAU_STRS = ["3e3", "5e3", "1e4", "2e4", "3e4", "5e4", "1e5"]
Q_STRS = ["0.1", "0.2", "0.3", "0.5", "0.75", "1.0"]

LABELS = ["2:1", "3:2", "other", "unstable"]
LABEL_TO_INT = {name: idx for idx, name in enumerate(LABELS)}
COLORS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728"]

def log_edges(vals):
    logs = np.log10(vals)
    mids = 0.5 * (logs[:-1] + logs[1:])
    first = logs[0] - (mids[0] - logs[0])
    last = logs[-1] + (logs[-1] - mids[-1])
    return 10.0 ** np.concatenate(([first], mids, [last]))

def linear_edges(vals):
    vals = np.asarray(vals, dtype=float)
    mids = 0.5 * (vals[:-1] + vals[1:])
    first = vals[0] - (mids[0] - vals[0])
    last = vals[-1] + (vals[-1] - mids[-1])
    return np.concatenate(([first], mids, [last]))

def main():
    taus = np.array([float(t) for t in TAU_STRS])
    qs = np.array([float(q) for q in Q_STRS])
    grid = np.zeros((len(qs), len(taus)), dtype=int)

    print(f"{'tau_a2':>7} {'q':>5} | {'outcome':>8} | {'P2/P1':>6} {'R_21':>6} {'R_32':>6} {'max_e':>6}")
    print("-" * 58)

    for j, q_str in enumerate(Q_STRS):
        q = float(q_str)
        for i, tau_str in enumerate(TAU_STRS):
            csv_path = Path(f"out/tau{tau_str}_q{q_str}.csv")
            df = pd.read_csv(csv_path)
            label, s = classify_run(df, q)
            grid[j, i] = LABEL_TO_INT[label]

            print(
                f"{tau_str:>7} {q_str:>5} | {label:>8} | "
                f"{s['mean_ratio']:6.3f} {s['R_21']:6.3f} {s['R_32']:6.3f} {s['max_e']:6.3f}"
            )

    cmap = ListedColormap(COLORS)
    norm = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], cmap.N)

    x_edges = log_edges(taus)
    y_edges = linear_edges(qs)

    fig, ax = plt.subplots(figsize=(8.5, 5.5))
    ax.pcolormesh(x_edges, y_edges, grid, cmap=cmap, norm=norm, edgecolors="white", linewidth=1.2)

    ax.set_xscale("log")
    ax.set_xticks(taus)
    ax.set_xticklabels(TAU_STRS)
    ax.set_yticks(qs)
    ax.set_yticklabels(Q_STRS)

    ax.set_xlabel(r"Saturn migration timescale $\tau_{a2}$ (yr)")
    ax.set_ylabel(r"Mass ratio $q = m_2 / m_1$")
    ax.set_title("Jupiter–Saturn Resonance Capture Map")

    legend_handles = [
        Patch(facecolor=c, edgecolor="black", label=lbl)
        for c, lbl in zip(COLORS, LABELS)
    ]
    ax.legend(handles=legend_handles, title="Outcome", loc="upper left", framealpha=0.95)

    fig.tight_layout()
    out_path = Path("figures/map.png")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()