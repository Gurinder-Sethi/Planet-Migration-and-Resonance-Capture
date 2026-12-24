# Planet Migration and Resonance Capture

*Independent project by Gurinder, BITS Pilani, December 2026.*

**When an outer giant planet migrates inward through a protoplanetary disk, when does it lock into a 2:1 or 3:2 mean-motion resonance with an inner giant—and when does it sweep straight past?**

![Jupiter–Saturn Resonance Capture Map](figures/map.png)
Across a 42-run grid of Saturn migration timescales ($\tau_{a2}$) and mass ratios ($q = m_2 / m_1$), slower migration and heavier outer planets capture into the 2:1 resonance (top-right), faster migration skips into 3:2 (middle), and only the fastest, lightest cases ($\tau_{a2} = 3 \times 10^3\ \text{yr}$, $q \le 0.3$) pass through both. No runs were flagged unstable (all $e < 0.3$), likely because eccentricity damping scales with migration ($\tau_e = \tau_{a2} / 100$).

---

## How to Run

Install Python dependencies (`pip install -r requirements.txt`), then compile, run the 42-simulation parallel sweep, and generate the map:

```bash
g++ -O2 -Wall -Wextra -std=c++17 main.cpp -o main
bash sweep.sh
python plot_map.py
```

Run the C++ physics unit tests and the Python test suite:

```bash
./main
python -m pytest -v
```

*(Optional: reproduce the single-run time-series figure with `python plot_migration.py` and the REBOUNDx cross-check with `python rebound_check.py`.)*

The FARGO3D configuration files (`.par` and `.cfg`) are saved in `fargo/`; copy the `.cfg` files into `planets/` and the `.par` files into `setups/fargo/` of a local [FARGO3D](https://github.com/FARGO3D/fargo3d) build, run `./fargo3d setups/fargo/fargo_jup_mig.par` and `./fargo3d setups/fargo/fargo_light_mig.par`, and plot the outputs with `python fargo/plot_density.py` and `python fargo/plot_orbit.py`.


---

## Method

* **Units and setup:** 2D $N$-body integration in solar units ($M_\odot$, $\text{AU}$, $\text{yr}$), where $G = 4\pi^2\ \text{AU}^3 / (M_\odot \cdot \text{yr}^2)$. All runs start in the centre-of-mass frame with a $1\,M_\odot$ star, Jupiter fixed at $m_1 = 9.55 \times 10^{-4}\,M_\odot$ and $a_1 = 5.2\ \text{AU}$ (no migration), and Saturn starting circular at $a_2 = 9.07\ \text{AU}$ ($P_2 / P_1 \approx 2.30$) with mass $m_2 = q\,m_1$.
* **Integrator:** Fixed-step fourth-order Runge–Kutta (RK4) at **1,000 steps per Jupiter orbit** ($\Delta t = T_{\text{Jup}} / 1000 \approx 0.0119\ \text{yr}$); the $10^{-6}$ energy target needs $\ge \sim 430$ steps per orbit, so 1,000 gives a $70\times$ margin. Each sweep run integrates for $0.6\,\tau_{a2}$ and outputs 2,001 snapshots.
* **Disk forces (Papaloizou & Larwood 2000; Lee & Peale 2002):** Applied to each planet using its position $\mathbf{r}$ and velocity $\mathbf{v}$ relative to the star, with an equal-and-opposite reaction acceleration $-\frac{m_p}{M_\star}\mathbf{a}_{\text{disk}}$ on the star to conserve linear momentum:

  $$\mathbf{a}_{\text{mig}} = -\frac{\mathbf{v}}{2\tau_a}, \qquad \mathbf{a}_{\text{ecc}} = -\frac{2(\mathbf{v}\cdot\mathbf{r})}{r^2\,\tau_e}\,\mathbf{r}$$

  In the sweep, Saturn migrates with $\tau_{a2}$ and both planets receive $\tau_e = \tau_{a2} / 100$.
* **Outcome classification (`src/analysis.py`):** Evaluated over the final 20% of each run (~400 samples) using the mean period ratio $\langle (a_2 / a_1)^{3/2} \rangle$ and the circular resultant length $R = |\langle e^{i\phi} \rangle|$ of the resonant angles $\phi_{2:1} = 2\lambda_2 - \lambda_1 - \varpi_1$ and $\phi_{3:2} = 3\lambda_2 - 2\lambda_1 - \varpi_1$:
  * **`unstable`:** any `NaN`, unbound orbit ($a \le 0$), or $e > 0.3$ at any point in the run.
  * **`2:1`:** $|\langle P_2 / P_1 \rangle - 2.0| < 0.08$ and $R_{2:1} > 0.8$.
  * **`3:2`:** $|\langle P_2 / P_1 \rangle - 1.5| < 0.08$ and $R_{3:2} > 0.8$.
  * **`other`:** passed through both 2:1 and 3:2 without locking (e.g., approaching 4:3).

---

## Validation

* **Integrator accuracy (conservative gravity):** For a circular $1\ \text{AU}$ orbit, relative energy error scales as $\propto \Delta t^5$ until hitting the double-precision roundoff floor ($\sim 10^{-13}$). Over $10^4$ Jupiter orbits of the unforced Star + Jupiter + Saturn system, the worst relative energy drift is $1.5 \times 10^{-8}$.
* **Analytical disk-force tests (`./main`):**
  1. *Migration:* $a_0 = 1\ \text{AU}$, $\tau_a = 2{,}000\ \text{yr}$ for $2{,}000\ \text{yr}$ reproduces $a = 1/e\ \text{AU}$ to within 1% (`PASS`).
  2. *Eccentricity damping:* $e_0 = 0.05$, $\tau_e = 1{,}000\ \text{yr}$ for $1{,}000\ \text{yr}$ reproduces $e = 0.05/e$ to within 3% while conserving total angular momentum to $|L / L_0 - 1| < 10^{-8}$ (`PASS`).
* **Analysis unit tests (`python -m pytest -v`):** Verifies `orbital_elements` on an exact $1\ \text{AU}$ circular orbit ($a = 1$, $e = 0$) and confirms `classify_run` labels saved reference runs correctly (`capture_21.csv` $\to$ `"2:1"`, `passed.csv` $\to$ `"other"`).
* **Independent cross-check against REBOUNDx (`rebound_check.py`):** Re-running the main 2:1 case ($\tau_{a2} = 10^5\ \text{yr}$, $\tau_e = 10^3\ \text{yr}$, $60{,}000\ \text{yr}$) with REBOUND (`ias15`) and REBOUNDx (`modify_orbits_forces`) initialized in the same star-centred frame gives agreement over the final 20% of the run to **0.004%** in mean $a_1$, **0.005%** in mean $a_2$, and **0.08°** in the $\phi_1$ libration centre, with capture times matching within the **50-year output spacing**. The tiny remaining difference comes from REBOUNDx applying `modify_orbits_forces` in Jacobi coordinates by default (vs. star-centred here) and using an adaptive 15th-order integrator (IAS15) vs. fixed-step RK4.

![C++ RK4 vs. REBOUNDx Comparison](figures/rebound_check.png)
An independent code (REBOUNDx with `ias15`) reproduces the same 2:1 capture, agreeing to 0.004–0.005% in final mean semimajor axes and 0.08° in the resonant libration centre.

---

## Results

![Jupiter–Saturn 2:1 Capture Time Series](figures/migration.png)
The period ratio stops at 2 and $\phi_1$ locks at about 9 kyr, confirming capture into the 2:1 resonance while both planets co-migrate inward together.

* **Resonant lock ($\phi_1$):** During the first $\sim 1\ \text{kyr}$, $\phi_1 = 2\lambda_2 - \lambda_1 - \varpi_1$ circulates across $[-180^\circ, 180^\circ]$, then hovers loosely near $0^\circ$ until $\sim 9\ \text{kyr}$—right as $P_2 / P_1$ reaches $2.0$—when it snaps into tight libration for the rest of the run, showing that the planets are locked. Mean longitude $\lambda$ is used instead of the true geometric angle so that Keplerian speed variations on eccentric orbits do not mask the resonant phase.
* **Co-migration and the $+15^\circ$ offset:** Once locked, Jupiter migrates inward from $5.2$ to $4.5\ \text{AU}$ despite having no migration force of its own, while both eccentricities settle at steady values ($e_1 \approx 0.025$) where resonant pumping balances disk damping. Because disk forces continuously remove angular momentum and damp eccentricities, $\phi_1$ shifts from the symmetric $0^\circ$ equilibrium to $\approx +15^\circ$ so the asymmetric gravitational tug at conjunction supplies a steady non-zero torque ($\propto \sin\phi_1$) transferring angular momentum out of Jupiter's orbit.
* **Mass dependence in the capture map:** Capture requires an adiabatic crossing ($t_{\text{cross}} \gtrsim T_{\text{lib}}$). A heavier Saturn widens the 2:1 resonance trap and shortens the libration period, allowing capture into 2:1 at faster migration rates where a lighter Saturn sweeps through into 3:2.

---

## Gas-Disk Check with FARGO3D

To connect the prescribed migration timescales in the $N$-body sweep to an actual gas disk, I ran the standard 2D isothermal `fargo` setup in [FARGO3D](https://github.com/FARGO3D/fargo3d) ($h = 0.05$, $\Sigma_0 = 6.4 \times 10^{-4}$, $\nu = 10^{-5}$, $384 \times 128$ polar grid), using $\mu = m_p / M_\star$ for the planet-to-star mass ratio (distinct from $q = m_2 / m_1$ above). I first ran a Jupiter-mass planet ($\mu = 10^{-3}$) held fixed for 50 orbits, and then ran both Jupiter ($\mu = 10^{-3}$, 9m 30s wall time) and a lighter planet ($\mu = 3 \times 10^{-5}$, 6m 29s wall time) free to migrate for 200 orbits on a single CPU core.

The fixed run reproduces the expected inner and outer spiral density wakes and a deep annular gap around $r = 1$. In the migrating runs, Jupiter moves inward to $a_{\text{final}} = 0.7646\,r_0$ with a second-half fitted timescale of $\tau_a \approx 968$ orbits, while the light planet moves to $a_{\text{final}} = 0.9774\,r_0$ with $\tau_a \approx 8{,}818$ orbits.

In linear Type I theory (Tanaka et al. 2002), the migration timescale scales inversely with planet mass ($\tau_a \propto \mu^{-1}$), so the $33\times$ lighter embedded planet naturally migrates much more slowly. By contrast, linear Type I scaling would predict Jupiter to migrate $\sim 33\times$ faster ($\tau_a \sim 265$ orbits); Jupiter's slower measured rate shows the gap depleting the torque-driving gas in the gap-opening (Type II-like) regime, though it is still much faster than the classic viscous timescale ($r^2 / \nu = 10^5$ code units $\approx 16{,}000$ orbits). These values are rough estimates: $\tau_a$ is fitted over the second half only, Jupiter's migration is still slowing down at 200 orbits, the runs use a single resolution in 2D isothermal gas, and starting at full mass (`MassTaper = 0`) causes the outward start-up bump over the first $\sim 8$ orbits. Even with those limits, the check shows where the prescribed $\tau_a$ values in the $N$-body sweep come from, and that in a real disk they depend strongly on planet mass and gap opening.

![FARGO3D Gas Surface Density](figures/fargo_density.png)
Gas surface density after 50 orbits with a fixed Jupiter-mass planet ($\mu = 10^{-3}$) at $r = 1$, showing the carved gap and inner/outer spiral density waves.

![FARGO3D Planet Migration](figures/fargo_migration.png)
Gas-driven orbital evolution over 200 orbits for Jupiter ($\mu = 10^{-3}$, $\tau_a \approx 968$ orbits) and a light planet ($\mu = 3 \times 10^{-5}$, $\tau_a \approx 8{,}818$ orbits), showing the initial `MassTaper = 0` start-up bump and the contrast between gap-opening (Type II-like) migration and embedded Type I drift.


---

## Limitations

* **Prescribed disk forces:** Migration and damping are imposed analytically by hand, so the disk cannot respond to the planets (no gap opening, shared gap, or torque saturation).
* **No outward migration reversal:** Because the $N$-body runs do not evolve the gas hydrodynamically—and the FARGO3D check models only a single planet—this repository cannot test the two-planet outward migration reversal of the Grand Tack scenario (Masset & Snellgrove 2001).
* **Simplified geometry and initial conditions:** The model is strictly coplanar (2D), starts all runs from the same initial orbital phases, and fixes $\tau_e = \tau_{a2} / 100$.
* **Coarse parameter grid:** The $7 \times 6$ sweep resolves the main regime boundaries but not fine structure near the transitions.

---

## References

* **Papaloizou, J. C. B., & Larwood, J. D. (2000).** On the orbital evolution and growth of protoplanets embedded in a gaseous disc. *MNRAS*, 315(4), 823–833.
* **Masset, F., & Snellgrove, M. (2001).** Reversing type II migration: resonance trapping of a lighter giant protoplanet. *MNRAS*, 320(4), L55–L59. *(Grand Tack mechanism)*
* **Lee, M. H., & Peale, S. J. (2002).** Dynamics and origin of the 2:1 orbital resonances of the GJ 876 planets. *ApJ*, 567(1), 596–609.
* **Rein, H., & Liu, S.-F. (2012).** REBOUND: an open-source multi-purpose N-body code for collisional dynamics. *A&A*, 537, A128.
* **Tamayo, D., Rein, H., Shi, P., & Hernandez, D. M. (2020).** REBOUNDx: a library for adding conservative and dissipative forces to otherwise symplectic N-body integrations. *MNRAS*, 491(2), 2885–2901.
* **Tanaka, H., Takeuchi, T., & Ward, W. R. (2002).** Three-dimensional interaction between a planet and an isothermal gaseous disk. I. Corotation and Lindblad torques and planet migration. *ApJ*, 565(2), 1257–1274.
* **Benítez-Llambay, P., & Masset, F. S. (2016).** FARGO3D: A new GPU-oriented MHD code. *ApJS*, 223(1), 11.

