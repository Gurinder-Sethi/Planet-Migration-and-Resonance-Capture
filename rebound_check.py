from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rebound
import reboundx

from src.analysis import orbital_elements, period_ratio, wrap_deg


def run_reboundx(times, m_jup=9.55e-4, m_sat=2.86e-4):
    sim = rebound.Simulation()
    sim.units = ("yr", "AU", "Msun")
    sim.integrator = "ias15"

    sim.add(m=1.0)
    sim.add(m=m_jup, a=5.2, e=0.0, primary=sim.particles[0])
    sim.add(m=m_sat, a=9.07, e=0.0, primary=sim.particles[0])
    sim.move_to_com()

    rebx = reboundx.Extras(sim)
    mof = rebx.load_force("modify_orbits_forces")
    rebx.add_force(mof)

    sim.particles[1].params["tau_e"] = -1e3
    sim.particles[2].params["tau_a"] = -1e5
    sim.particles[2].params["tau_e"] = -1e3

    n = len(times)
    a1 = np.empty(n)
    a2 = np.empty(n)
    lam1 = np.empty(n)
    lam2 = np.empty(n)
    varpi1 = np.empty(n)

    for k, t in enumerate(times):
        sim.integrate(t)
        star = sim.particles[0]
        o1 = sim.particles[1].orbit(primary=star)
        o2 = sim.particles[2].orbit(primary=star)
        a1[k] = o1.a
        a2[k] = o2.a
        lam1[k] = o1.l
        lam2[k] = o2.l
        varpi1[k] = o1.pomega
    
    return a1, a2, lam1, lam2, varpi1

def estimate_capture_time(t, pratio, threshold=2.05, window_yr=500.0):
    dt_out = float(np.median(np.diff(t)))
    window = max(1, int(round(window_yr / dt_out)))
    smoothed = (
        pd.Series(pratio)
        .rolling(window=window, center=True, min_periods=1)
        .mean()
        .to_numpy()
    )
    idx = np.where(smoothed < threshold)[0]
    return float(t[idx[0]]) if len(idx) > 0 else np.nan

def circular_mean_deg(phi_rad):
    return float(np.degrees(np.angle(np.mean(np.exp(1j * phi_rad)))))

def main():
    csv_path = Path("migration_raw.csv")
    if not csv_path.exists():
        csv_path = Path("tests/data/capture_21.csv")

    df = pd.read_csv(csv_path)
    t_cpp = df["t"].to_numpy()
    m_jup = 9.55e-4
    m_sat = 2.86e-4

    a1_cpp, _, varpi1_cpp, lam1_cpp = orbital_elements(df, 1, m_jup)
    a2_cpp, _, _, lam2_cpp = orbital_elements(df, 2, m_sat)
    pr_cpp = period_ratio(a1_cpp, a2_cpp)
    phi1_cpp_rad = 2.0 * lam2_cpp - lam1_cpp - varpi1_cpp
    phi1_cpp_deg = wrap_deg(phi1_cpp_rad)

    t_reb = np.linspace(0.0, 60000.0, 1201)
    a1_reb, a2_reb, lam1_reb, lam2_reb, varpi1_reb = run_reboundx(t_reb, m_jup, m_sat)
    pr_reb = period_ratio(a1_reb, a2_reb)
    phi1_reb_rad = 2.0 * lam2_reb - lam1_reb - varpi1_reb
    phi1_reb_deg = wrap_deg(phi1_reb_rad)

    tail_cpp = int(0.8 * len(t_cpp))
    tail_reb = int(0.8 * len(t_reb))

    tcap_cpp = estimate_capture_time(t_cpp, pr_cpp)
    tcap_reb = estimate_capture_time(t_reb, pr_reb)
    lib_cpp = circular_mean_deg(phi1_cpp_rad[tail_cpp:])
    lib_reb = circular_mean_deg(phi1_reb_rad[tail_reb:])

    a1_cpp_mean = float(np.mean(a1_cpp[tail_cpp:]))
    a1_reb_mean = float(np.mean(a1_reb[tail_reb:]))
    a2_cpp_mean = float(np.mean(a2_cpp[tail_cpp:]))
    a2_reb_mean = float(np.mean(a2_reb[tail_reb:]))

    dt_out = float(np.median(np.diff(t_cpp)))
    cap_diff = abs(tcap_cpp - tcap_reb)
    cap_diff_str = (
        f"< {dt_out:.0f} yr"
        if cap_diff < dt_out
        else f"{cap_diff / tcap_reb * 100:.4f} %"
    )

    a1_diff_pct = abs(a1_cpp_mean - a1_reb_mean) / a1_reb_mean * 100.0
    a2_diff_pct = abs(a2_cpp_mean - a2_reb_mean) / a2_reb_mean * 100.0

    print(f"{'Metric':<24} | {'C++ (RK4)':>12} | {'REBOUNDx':>12} | {'Diff':>12}")
    print("-" * 70)
    print(f"{'Capture time (yr)':<24} | {tcap_cpp:12.1f} | {tcap_reb:12.1f} | {cap_diff_str:>12}")
    print(f"{'Mean a1, last 20% (AU)':<24} | {a1_cpp_mean:12.5f} | {a1_reb_mean:12.5f} | {a1_diff_pct:10.4f} %")
    print(f"{'Mean a2, last 20% (AU)':<24} | {a2_cpp_mean:12.5f} | {a2_reb_mean:12.5f} | {a2_diff_pct:10.4f} %")
    print(f"{'Libration centre (deg)':<24} | {lib_cpp:12.2f} | {lib_reb:12.2f} | {lib_cpp - lib_reb:+11.2f}°")

    fig, axes = plt.subplots(2, 1, figsize=(9, 6.5), sharex=True)

    axes[0].plot(t_cpp / 1e3, pr_cpp, label="C++ (RK4)", linewidth=1.6)
    axes[0].plot(t_reb / 1e3, pr_reb, "--", label="REBOUNDx (IAS15)", linewidth=1.6)
    axes[0].axhline(2.0, color="k", linestyle=":", linewidth=1.0, label="2:1 (2.0)")
    axes[0].set_ylabel("Period ratio $P_2 / P_1$")
    axes[0].set_title("C++ RK4 vs. REBOUNDx (IAS15) — 2:1 Resonance Capture")
    axes[0].legend(loc="upper right")
    axes[0].grid(alpha=0.3)

    axes[1].plot(t_cpp / 1e3, phi1_cpp_deg, ".", markersize=2.5, alpha=0.8, label="C++ (RK4)")
    axes[1].plot(t_reb / 1e3, phi1_reb_deg, ".", markersize=2.5, alpha=0.8, label="REBOUNDx (IAS15)")
    axes[1].set_ylabel(r"$\phi_1 = 2\lambda_2 - \lambda_1 - \varpi_1$ (deg)")
    axes[1].set_xlabel("Time (kyr)")
    axes[1].set_ylim(-180, 180)
    axes[1].set_yticks([-180, -90, 0, 90, 180])
    axes[1].legend(loc="upper right", markerscale=3)
    axes[1].grid(alpha=0.3)

    fig.tight_layout()
    out_path = Path("figures/rebound_check.png")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    print(f"\nSaved {out_path}")

if __name__ == "__main__":
    main()