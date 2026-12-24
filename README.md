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






%% ekf_vs_ukf_benchmark.m
% Reproducible Monte Carlo comparison of EKF vs. UKF for 2D inertial
% navigation with quadratic aerodynamic drag across 7 stress scenarios.
%
% Key fixes applied over initial draft:
%  1. Paired common-random-numbers for intermittent x-position noise (fair EKF vs UKF).
%  2. Safe convergence indexing (prevents t(NaN) crash when a run does not converge).
%  3. Snapshot storage for mc == 1 per scenario (fixes overwritten plot bug).
%  4. Joseph-form covariance update for EKF numerical stability.
%  5. Summary table includes convergence rate (%) and mean runtime (ms),
%     plus automatic PNG figure export into figures/.

clear; clc; close all;

%% ---------------- Configuration ----------------
ENABLE_SAVE_FIGURES = true;
if ENABLE_SAVE_FIGURES && exist('figures', 'dir') ~= 7
    mkdir('figures');
end

dt = 0.01;
T = 20;
t = 0:dt:T;
n = length(t);
nx = 8;          % [x, y, vx, vy, ax, ay, bx, by]
MC = 30;
rng_seed = 0;

conv_thr = 1.0;        % m
conv_window = 1.0;     % s
window_steps = round(conv_window / dt);

Q = diag([1e-6, 1e-6, 1e-5, 1e-5, 5e-3, 5e-3, 1e-6, 1e-6]);
h_meas_noise_std = 0.8;
acc_noise_std = 0.05;
R_base = diag([h_meas_noise_std^2, acc_noise_std^2, acc_noise_std^2]);
H_base = [0 1 0 0 0 0 0 0;
          0 0 0 0 1 0 1 0;
          0 0 0 0 0 1 0 1];

x0 = zeros(nx, 1);
P0 = diag([1, 1, 1, 1, 0.5, 0.5, 0.1, 0.1]);

% UKF scaled unscented transform parameters
alpha = 1e-3; kappa = 0; beta = 2;
lambda = alpha^2 * (nx + kappa) - nx;
c_ukf = nx + lambda;
Wm = [lambda / c_ukf, repmat(1 / (2 * c_ukf), 1, 2 * nx)];
Wc = Wm;
Wc(1) = Wc(1) + (1 - alpha^2 + beta);

methods = {'EKF', 'UKF'};
n_methods = numel(methods);
states = {'x', 'y', 'vx', 'vy', 'ax', 'ay', 'bx', 'by'};
n_states = numel(states);

%% ---------------- Stress Scenarios ----------------
scenarios = {
    struct('name','baseline','k_drag',0.02,'acc_noise_scale',1.0,'h_noise_scale',1.0,...
        'bias_jump',false,'bias_jump_time',NaN,'bias_jump_amount',[0;0],...
        'intermittent_x',false,'M_sec',Inf,'sigma_x',NaN)
    struct('name','high_acc_noise','k_drag',0.02,'acc_noise_scale',3.0,'h_noise_scale',1.0,...
        'bias_jump',false,'bias_jump_time',NaN,'bias_jump_amount',[0;0],...
        'intermittent_x',false,'M_sec',Inf,'sigma_x',NaN)
    struct('name','high_baro_noise','k_drag',0.02,'acc_noise_scale',1.0,'h_noise_scale',3.0,...
        'bias_jump',false,'bias_jump_time',NaN,'bias_jump_amount',[0;0],...
        'intermittent_x',false,'M_sec',Inf,'sigma_x',NaN)
    struct('name','bias_jump','k_drag',0.02,'acc_noise_scale',1.0,'h_noise_scale',1.0,...
        'bias_jump',true,'bias_jump_time',8.0,'bias_jump_amount',[0.5;-0.2],...
        'intermittent_x',false,'M_sec',Inf,'sigma_x',NaN)
    struct('name','high_drag','k_drag',0.06,'acc_noise_scale',1.0,'h_noise_scale',1.0,...
        'bias_jump',false,'bias_jump_time',NaN,'bias_jump_amount',[0;0],...
        'intermittent_x',false,'M_sec',Inf,'sigma_x',NaN)
    struct('name','intermittent_x_1s','k_drag',0.02,'acc_noise_scale',1.0,'h_noise_scale',1.0,...
        'bias_jump',false,'bias_jump_time',NaN,'bias_jump_amount',[0;0],...
        'intermittent_x',true,'M_sec',1.0,'sigma_x',0.5)
    struct('name','stress_noise_bias','k_drag',0.06,'acc_noise_scale',5.0,'h_noise_scale',3.0,...
        'bias_jump',true,'bias_jump_time',5.0,'bias_jump_amount',[1.0;-0.5],...
        'intermittent_x',true,'M_sec',0.5,'sigma_x',1.0)
};
n_scen = numel(scenarios);

%% ---------------- Storage ----------------
rmse_all = zeros(n_scen, n_methods, n_states, MC);
time_all = zeros(n_scen, n_methods, MC);
conv_all = nan(n_scen, n_methods, MC);
snap = struct('name', {}, 'truth', {}, 'ekf', {}, 'ukf', {});

I_nx = eye(nx);

%% ---------------- Main Monte Carlo ----------------
for si = 1:n_scen
    sc = scenarios{si};
    fprintf('Scenario %d/%d: %s\n', si, n_scen, sc.name);
    M_steps = sc.intermittent_x * max(1, round(sc.M_sec / dt)) + ~sc.intermittent_x * Inf;

    for mc = 1:MC
        rng(rng_seed + si * 1000 + mc);

        % --- Truth trajectory ---
        k_drag = sc.k_drag;
        ax_cmd = 1.5 + 0.5 * sin(0.2 * t);
        ay_cmd = 0.5 + 0.3 * cos(0.1 * t);
        vx = zeros(1, n); vy = zeros(1, n);
        x_tr = zeros(1, n); y_tr = zeros(1, n);
        for k = 2:n
            ax_eff = ax_cmd(k) - k_drag * vx(k-1) * abs(vx(k-1));
            ay_eff = ay_cmd(k) - k_drag * vy(k-1) * abs(vy(k-1));
            vx(k) = vx(k-1) + ax_eff * dt;
            vy(k) = vy(k-1) + ay_eff * dt;
            x_tr(k) = x_tr(k-1) + vx(k) * dt + 0.5 * ax_eff * dt^2;
            y_tr(k) = y_tr(k-1) + vy(k) * dt + 0.5 * ay_eff * dt^2;
        end

        bias0 = [0.05; -0.03];
        drift_rate = [1e-3; -8e-4];
        bias_true = zeros(2, n);
        bias_true(:, 1) = bias0;
        for k = 2:n
            bias_true(:, k) = bias_true(:, k-1) + drift_rate * dt + 1e-5 * randn(2, 1);
        end
        if sc.bias_jump
            jt = round(sc.bias_jump_time / dt);
            bias_true(:, jt:end) = bias_true(:, jt:end) + sc.bias_jump_amount;
        end

        % Pre-generate paired measurements (shared identically by EKF & UKF)
        ax_meas = ax_cmd + bias_true(1, :) + sc.acc_noise_scale * acc_noise_std * randn(1, n);
        ay_meas = ay_cmd + bias_true(2, :) + sc.acc_noise_scale * acc_noise_std * randn(1, n);
        h_meas  = y_tr + sc.h_noise_scale * h_meas_noise_std * randn(1, n);
        if sc.intermittent_x
            zx_meas = x_tr + sc.sigma_x * randn(1, n);
        else
            zx_meas = nan(1, n);
        end

        truth_full = [x_tr; y_tr; vx; vy; ax_cmd; ay_cmd; bias_true(1, :); bias_true(2, :)];

        %% --- EKF ---
        x_est = zeros(nx, n);
        x_est(:, 1) = x0;
        P = P0;
        tic;
        for k = 2:n
            s = x_est(:, k-1);
            vx_e = s(3); vy_e = s(4); ax_e = s(5); ay_e = s(6); bx_e = s(7); by_e = s(8);
            ax_eff = ax_e - k_drag * vx_e * abs(vx_e);
            ay_eff = ay_e - k_drag * vy_e * abs(vy_e);

            x_pred = [
                s(1) + vx_e * dt + 0.5 * ax_eff * dt^2;
                s(2) + vy_e * dt + 0.5 * ay_eff * dt^2;
                vx_e + ax_eff * dt;
                vy_e + ay_eff * dt;
                ax_e; ay_e; bx_e; by_e
            ];

            F_j = I_nx;
            d_ax = -2 * k_drag * abs(vx_e); if abs(vx_e) < 1e-9, d_ax = 0; end
            d_ay = -2 * k_drag * abs(vy_e); if abs(vy_e) < 1e-9, d_ay = 0; end
            F_j(1, 3) = dt + 0.5 * dt^2 * d_ax; F_j(1, 5) = 0.5 * dt^2;
            F_j(2, 4) = dt + 0.5 * dt^2 * d_ay; F_j(2, 6) = 0.5 * dt^2;
            F_j(3, 3) = 1 + dt * d_ax;          F_j(3, 5) = dt;
            F_j(4, 4) = 1 + dt * d_ay;          F_j(4, 6) = dt;
            P_pred = F_j * P * F_j' + Q;

            H = H_base; R = R_base; z = [h_meas(k); ax_meas(k); ay_meas(k)];
            if isfinite(M_steps) && mod(k - 1, M_steps) == 0
                H = [H; 1 0 0 0 0 0 0 0];
                z = [z; zx_meas(k)];
                R = blkdiag(R, sc.sigma_x^2);
            end

            S_inn = H * P_pred * H' + R;
            K = (P_pred * H') / S_inn;
            x_est(:, k) = x_pred + K * (z - H * x_pred);
            IKH = I_nx - K * H;
            P = IKH * P_pred * IKH' + K * R * K';   % Joseph form
            P = 0.5 * (P + P');
        end
        time_all(si, 1, mc) = toc;
        err_ekf = x_est - truth_full;
        rmse_all(si, 1, :, mc) = sqrt(mean(err_ekf.^2, 2));

        abs_err_x = abs(err_ekf(1, :));
        conv_idx = NaN;
        for kk = 1:(n - window_steps)
            if all(abs_err_x(kk:kk + window_steps - 1) < conv_thr)
                conv_idx = kk;
                break;
            end
        end
        if ~isnan(conv_idx)
            conv_all(si, 1, mc) = t(conv_idx);
        end

        %% --- UKF ---
        xu = zeros(nx, n);
        xu(:, 1) = x0;
        Pu = P0;
        tic;
        for k = 2:n
            try
                sqrtP = chol(c_ukf * Pu, 'lower');
            catch
                sqrtP = chol(c_ukf * (Pu + 1e-10 * I_nx), 'lower');
            end
            sigma_pts = zeros(nx, 2 * nx + 1);
            sigma_pts(:, 1) = xu(:, k-1);
            for i = 1:nx
                sigma_pts(:, 1 + i)      = xu(:, k-1) + sqrtP(:, i);
                sigma_pts(:, 1 + nx + i) = xu(:, k-1) - sqrtP(:, i);
            end

            sigma_pred = zeros(nx, 2 * nx + 1);
            for i = 1:(2 * nx + 1)
                s = sigma_pts(:, i);
                vx_e = s(3); vy_e = s(4); ax_e = s(5); ay_e = s(6); bx_e = s(7); by_e = s(8);
                ax_eff = ax_e - k_drag * vx_e * abs(vx_e);
                ay_eff = ay_e - k_drag * vy_e * abs(vy_e);
                sigma_pred(:, i) = [
                    s(1) + vx_e * dt + 0.5 * ax_eff * dt^2;
                    s(2) + vy_e * dt + 0.5 * ay_eff * dt^2;
                    vx_e + ax_eff * dt;
                    vy_e + ay_eff * dt;
                    ax_e; ay_e; bx_e; by_e
                ];
            end

            x_pred_mean = sigma_pred * Wm';
            P_pred = Q;
            for i = 1:(2 * nx + 1)
                dx = sigma_pred(:, i) - x_pred_mean;
                P_pred = P_pred + Wc(i) * (dx * dx');
            end
            P_pred = 0.5 * (P_pred + P_pred');

            H = H_base; R = R_base; z = [h_meas(k); ax_meas(k); ay_meas(k)];
            if isfinite(M_steps) && mod(k - 1, M_steps) == 0
                H = [H; 1 0 0 0 0 0 0 0];
                z = [z; zx_meas(k)];
                R = blkdiag(R, sc.sigma_x^2);
            end

            z_sigma = H * sigma_pred;
            z_pred = z_sigma * Wm';
            nz = length(z);
            Pzz = R;
            Pxz = zeros(nx, nz);
            for i = 1:(2 * nx + 1)
                dx = sigma_pred(:, i) - x_pred_mean;
                dz = z_sigma(:, i) - z_pred;
                Pzz = Pzz + Wc(i) * (dz * dz');
                Pxz = Pxz + Wc(i) * (dx * dz');
            end
            Pzz = 0.5 * (Pzz + Pzz');
            K = Pxz / Pzz;
            xu(:, k) = x_pred_mean + K * (z - z_pred);
            Pu = P_pred - K * Pzz * K';
            Pu = 0.5 * (Pu + Pu');
        end
        time_all(si, 2, mc) = toc;
        err_ukf = xu - truth_full;
        rmse_all(si, 2, :, mc) = sqrt(mean(err_ukf.^2, 2));

        abs_err_x = abs(err_ukf(1, :));
        conv_idx = NaN;
        for kk = 1:(n - window_steps)
            if all(abs_err_x(kk:kk + window_steps - 1) < conv_thr)
                conv_idx = kk;
                break;
            end
        end
        if ~isnan(conv_idx)
            conv_all(si, 2, mc) = t(conv_idx);
        end

        % Save first MC run per scenario for accurate plotting
        if mc == 1
            snap(si).name = sc.name;
            snap(si).truth = truth_full;
            snap(si).ekf = x_est;
            snap(si).ukf = xu;
        end
    end
end

%% ---------------- Summary Table ----------------
fprintf('\n================================================================\n');
fprintf('  EKF vs. UKF STRESS BENCHMARK SUMMARY (MC = %d per scenario)\n', MC);
fprintf('================================================================\n');
for si = 1:n_scen
    fprintf('\nScenario: %s\n', scenarios{si}.name);
    for mi = 1:n_methods
        conv_rate = 100 * mean(~isnan(conv_all(si, mi, :)));
        mean_conv = mean(conv_all(si, mi, :), 'omitnan');
        mean_ms = 1000 * mean(time_all(si, mi, :));
        fprintf('  %s | Conv: %.0f%% (mean %.2f s) | Runtime: %.1f ms\n', ...
            methods{mi}, conv_rate, mean_conv, mean_ms);
        fprintf('    RMSE x=%.3f±%.3f, y=%.3f±%.3f, vx=%.3f±%.3f, vy=%.3f±%.3f\n', ...
            mean(rmse_all(si,mi,1,:)), std(rmse_all(si,mi,1,:)), ...
            mean(rmse_all(si,mi,2,:)), std(rmse_all(si,mi,2,:)), ...
            mean(rmse_all(si,mi,3,:)), std(rmse_all(si,mi,3,:)), ...
            mean(rmse_all(si,mi,4,:)), std(rmse_all(si,mi,4,:)));
    end
end

%% ---------------- Accurate Per-Scenario Plots ----------------
for si = 1:n_scen
    fig = figure('Name', snap(si).name, 'Color', 'w', 'Position', [100 100 900 580]);
    for st = 1:4
        subplot(2, 2, st); hold on;
        plot(t, snap(si).truth(st, :), 'k', 'LineWidth', 1.4);
        plot(t, snap(si).ekf(st, :), 'r--', 'LineWidth', 1.1);
        plot(t, snap(si).ukf(st, :), 'b:', 'LineWidth', 1.3);
        xlabel('Time [s]'); ylabel(states{st}); grid on;
        legend('Truth', 'EKF', 'UKF', 'Location', 'best');
        title(sprintf('%s - %s (MC #1)', strrep(snap(si).name, '_', ' '), states{st}));
    end
    if ENABLE_SAVE_FIGURES
        exportgraphics(fig, fullfile('figures', ['ekf_ukf_' snap(si).name '.png']), 'Resolution', 150);
    end
end

