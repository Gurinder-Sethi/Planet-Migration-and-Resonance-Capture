import numpy as np

G = 4.0 * np.pi**2

def wrap_pi(angle):
    return np.angle(np.exp(1j * angle))

def wrap_deg(angle):
    return np.degrees(wrap_pi(angle))

def orbital_elements(df, i, m, m_star = 1.0):
    
    rx = df[f"x{i}"].to_numpy() - df["x0"].to_numpy()
    ry = df[f"y{i}"].to_numpy() - df["y0"].to_numpy()
    vx = df[f"vx{i}"].to_numpy() - df["vx0"].to_numpy()
    vy = df[f"vy{i}"].to_numpy() - df["vy0"].to_numpy()

    r = np.hypot(rx, ry)
    v2 = vx**2 + vy**2
    rdotv = rx * vx + ry * vy
    mu = G * (m_star + m)

    a = 1.0 / (2.0 / r - v2 / mu)

    c1 = v2 / mu - 1.0 / r
    c2 = rdotv / mu
    ex = c1 * rx - c2 * vx
    ey = c1 * ry - c2 * vy
    e = np.hypot(ex, ey)

    varpi = np.arctan2(ey, ex)

    f = wrap_pi(np.arctan2(ry, rx) - varpi)

    E = 2.0 * np.arctan(np.sqrt((1.0 - e) / (1.0 + e)) * np.tan(0.5 * f))
    M = E - e * np.sin(E)
    lam = M + varpi

    return a, e, varpi, lam

def period_ratio(a1, a2):
    return (a2 / a1) ** 1.5

def resonant_angles(lam1, lam2, varpi1, varpi2):
    phi1 = wrap_deg(2.0 * lam2 - lam1 - varpi1)
    phi2 = wrap_deg(2.0 * lam2 - lam1 - varpi2)
    return phi1, phi2

def resultant_length(phi_rad):
    return float(np.abs(np.mean(np.exp(1j * phi_rad))))

def classify_run(df, q, m_jup=9.55e-4, ratio_tol=0.08, R_thresh=0.8, e_max=0.3):
    m_sat = q * m_jup
    a1, e1, varpi1, lam1 = orbital_elements(df, 1, m_jup)
    a2, e2, varpi2, lam2 = orbital_elements(df, 2, m_sat)

    arrays = (a1, a2, e1, e2)
    if any(not np.all(np.isfinite(arr)) for arr in arrays):
        return "unstable", {"mean_ratio": np.nan, "R_21": np.nan, "R_32": np.nan, "max_e": np.nan}
    
    max_e = float(max(np.max(e1), np.max(e2)))
    if np.any(a1 <= 0.0) or np.any(a2 <= 0.0) or max_e > e_max:
        return "unstable", {"mean_ratio": np.nan, "R_21": np.nan, "R_32": np.nan, "max_e": np.nan}
    
    start = int(0.8 * len(df))
    mean_ratio = float(np.mean(period_ratio(a1[start:], a2[start:])))

    phi_21 = 2.0 * lam2[start:] - lam1[start:] - varpi1[start:]
    phi_32 = 3.0 * lam2[start:] - 2.0 * lam1[start:] - varpi1[start:]

    R_21 = resultant_length(phi_21)
    R_32 = resultant_length(phi_32)

    stats = {
        "mean_ratio": mean_ratio, "R_21": R_21, "R_32": R_32, "max_e": max_e,
    }

    if abs(mean_ratio - 2.0) < ratio_tol and R_21 > R_thresh:
        return "2:1", stats
    if abs(mean_ratio - 1.5) < ratio_tol and R_32 > R_thresh:
        return "3:2", stats
    return "other", stats