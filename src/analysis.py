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