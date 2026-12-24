# EKF-vs-UKF-Inertial-Navigation-Benchmark

Reproducible MATLAB Monte Carlo benchmark comparing an **Extended Kalman Filter (EKF)** and an **Unscented Kalman Filter (UKF)** on an 8-state 2D inertial navigation problem with quadratic aerodynamic drag.

## States & Measurements
- **State vector ($n_x = 8$):** $[x, y, v_x, v_y, a_x, a_y, b_x, b_y]^\top$ (position, velocity, acceleration, accelerometer bias).
- **Sensors:** Barometer ($y$), biased accelerometer ($a_x, a_y$), and optional intermittent position fixes ($x$).

## Stress Scenarios (30 Paired Monte Carlo Runs Each)
1. `baseline` — Nominal drag & noise
2. `high_acc_noise` — 3× accelerometer noise
3. `high_baro_noise` — 3× barometer noise
4. `bias_jump` — Sudden accelerometer bias step at $t = 8\,\text{s}$
5. `high_drag` — 3× quadratic drag coefficient ($k_{\text{drag}} = 0.06$)
6. `intermittent_x_1s` — Intermittent position aiding every $1.0\,\text{s}$
7. `stress_noise_bias` — Combined high drag, 5× acc noise, 3× baro noise, bias jump, and $0.5\,\text{s}$ intermittent fixes

## Implementation Hygiene
- **Paired common random numbers:** EKF and UKF receive identical truth trajectories and measurement noise realizations (including intermittent $x$ updates).
- **Numerical stability:** Joseph-form covariance update for EKF and symmetric projection for both filters.
- **Metrics:** Per-state RMSE, convergence rate (%), mean convergence time, and average runtime (ms).

## How to Run
Run `ekf_vs_ukf_benchmark.m` in MATLAB. Figures are saved automatically to `figures/`.

## Author
- **Hooman Moazami** · [ORCID](https://orcid.org/0009-0006-5404-8909) · hoomanmoazami@gmail.com
