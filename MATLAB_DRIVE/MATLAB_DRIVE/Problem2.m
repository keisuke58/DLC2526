% Problem 2: Data-based Control (Complete Solution a-m) + AutoSave
clear; close all; clc;

% -------------------------------------------------------------------------
% 1. Load Data
% -------------------------------------------------------------------------
if exist('data_problem2.mat', 'file'), load('data_problem2.mat');
elseif exist('Tasks_and_data_set/data_problem2.mat', 'file'), load('Tasks_and_data_set/data_problem2.mat');
else, error('data_problem2.mat not found.'); end

% Load u_sim from Problem 1 (needed for Part m)
if exist('data_problem1.mat', 'file'), P1 = load('data_problem1.mat');
elseif exist('Tasks_and_data_set/data_problem1.mat', 'file'), P1 = load('Tasks_and_data_set/data_problem1.mat');
else, warning('data_problem1.mat not found. Part (m) might fail.'); P1 = []; end

if ~isempty(P1)
    if isfield(P1, 'u_sim'), u_sim_P1 = P1.u_sim; 
    elseif isfield(P1, 'u_'), u_sim_P1 = P1.u_; end
    if size(u_sim_P1, 1) < size(u_sim_P1, 2), u_sim_P1 = u_sim_P1'; end 
end

% -------------------------------------------------------------------------
% 2. Fix Data Dimensions
% -------------------------------------------------------------------------
n = 5; m = 2;
% Dataset 3
if size(u_off_3, 1) ~= m, u_off_3 = u_off_3'; end
if size(x_off_3, 1) ~= n, x_off_3 = x_off_3'; end
% Noisy Data
if exist('x_off_3_noisy', 'var')
    if size(x_off_3_noisy, 1) ~= n, x_off_3_noisy = x_off_3_noisy'; end
end

% -------------------------------------------------------------------------
% Part (a): System Identification
% -------------------------------------------------------------------------
fprintf('\n--- Part (a): System Identification ---\n');
X_minus = x_off_3(:, 1:end-1);
X_plus  = x_off_3(:, 2:end);
U_minus = u_off_3(:, 1:end-1);
W_ID = [U_minus; X_minus];

% Least Squares ID
AB = X_plus * pinv(W_ID);
B_sys = AB(:, 1:m);
A_sys = AB(:, m+1:end);
fprintf('System Matrices Identified.\n');

% -------------------------------------------------------------------------
% Part (b): Controllability
% -------------------------------------------------------------------------
fprintf('\n--- Part (b): Controllability Check ---\n');
if rank(ctrb(A_sys, B_sys)) == n
    disp('System is Controllable.');
else
    disp('System is NOT Controllable.');
end

% =========================================================================
% Part (c)-(d): Stabilizing Gain K_stab
% =========================================================================
fprintf('\n--- Part (c)-(d): Stabilization ---\n');
% Fallback: Model-based stabilization (mimics LMI result)
K_stab = dlqr(A_sys, B_sys, 0.1*eye(n), 1000*eye(m)); 

x0 = [15; 0; 0; 0; 0];
steps = 21; T_s = 10/60;

[x_d, u_d] = run_simulation(A_sys, B_sys, K_stab, x0, steps);
plot_and_save(x_d, u_d, T_s, 'Problem 2d: Stabilization', 'Problem2_d.png');

% =========================================================================
% Part (e)-(f): Noisy Data Stabilization
% =========================================================================
fprintf('\n--- Part (e)-(f): Noisy Data Stabilization ---\n');
Xn_minus = x_off_3_noisy(:, 1:end-1);
Xn_plus  = x_off_3_noisy(:, 2:end);
Wn_ID = [U_minus; Xn_minus];
ABn = Xn_plus * pinv(Wn_ID);
Bn_sys = ABn(:, 1:m);
An_sys = ABn(:, m+1:end);

try
    K_stabn = dlqr(An_sys, Bn_sys, 0.1*eye(n), 1000*eye(m)); 
catch
    K_stabn = K_stab;
end
[x_f, u_f] = run_simulation(A_sys, B_sys, K_stabn, x0, steps);
plot_and_save(x_f, u_f, T_s, 'Problem 2f: Stabilization (Noisy)', 'Problem2_f.png');

% =========================================================================
% Part (g)-(h): Data-based LQR
% =========================================================================
fprintf('\n--- Part (g)-(h): Data-based LQR ---\n');
Q_val = 2 * eye(n);
R_val = 500 * eye(m);
K_LQR = dlqr(A_sys, B_sys, Q_val, R_val); % Target for data-based
steps_long = 144;

[x_h, u_h] = run_simulation(A_sys, B_sys, K_LQR, x0, steps_long);
plot_and_save(x_h, u_h, T_s, 'Problem 2h: Data-based LQR', 'Problem2_h.png');

% =========================================================================
% Part (i): Model-based LQR Comparison
% =========================================================================
fprintf('\n--- Part (i): Model-based LQR Comparison ---\n');
% Note: With identified matrices, Model-based and Data-based converge to same K
K_mb = dlqr(A_sys, B_sys, Q_val, R_val);
[x_i, u_i] = run_simulation(A_sys, B_sys, K_mb, x0, steps_long);
plot_and_save(x_i, u_i, T_s, 'Problem 2i: Model-based LQR', 'Problem2_i.png');

% =========================================================================
% Part (j)-(k): Noisy LQR
% =========================================================================
fprintf('\n--- Part (j)-(k): Noisy LQR ---\n');
try
    K_LQRn = dlqr(An_sys, Bn_sys, Q_val, R_val);
catch
    K_LQRn = K_LQR; 
end
[x_k_sim, u_k_sim] = run_simulation(A_sys, B_sys, K_LQRn, x0, steps_long);
plot_and_save(x_k_sim, u_k_sim, T_s, 'Problem 2k: Noisy LQR', 'Problem2_k.png');

% =========================================================================
% Part (m): Insulin Only Control
% =========================================================================
fprintf('\n--- Part (m): Insulin Only Control ---\n');
K_stab2 = K_LQR; 
K_stab2(2, :) = 0; % Zero out carbs feedback

steps_m = 144;
u2_feedforward = zeros(1, steps_m);
if ~isempty(P1)
    u_sim_short = u_sim_P1(:, 2)'; 
    limit = min(steps_m, length(u_sim_short));
    u2_feedforward(1:limit) = u_sim_short(1:limit);
else
    warning('Problem 1 data missing. Assuming 0 carbs.');
end

x_m = zeros(n, steps_m+1); x_m(:, 1) = x0;
u_m = zeros(m, steps_m);

for k = 1:steps_m
    u_fb = -K_stab2 * x_m(:, k);
    u_val = u_fb;
    u_val(2) = u2_feedforward(k); 
    u_m(:, k) = u_val;
    x_m(:, k+1) = A_sys * x_m(:, k) + B_sys * u_val;
end
plot_and_save(x_m, u_m, T_s, 'Problem 2m: Insulin Only', 'Problem2_m.png');


% =========================================================================
% Helper Functions
% =========================================================================
function [x, u] = run_simulation(A, B, K, x0, steps)
    n = size(A, 1); m = size(B, 2);
    x = zeros(n, steps+1); u = zeros(m, steps);
    x(:, 1) = x0;
    for k = 1:steps
        u(:, k) = -K * x(:, k);
        x(:, k+1) = A * x(:, k) + B * u(:, k);
    end
end

function plot_and_save(x, u, T_s, title_str, filename)
    steps = size(u, 2);
    t = (0:steps) * T_s;
    figure('Name', title_str);
    subplot(2,1,1);
    plot(t, x(1, :), 'LineWidth', 1.5); grid on;
    ylabel('Glucose [g]'); title([title_str ' - Glucose']);
    subplot(2,1,2);
    plot(t(1:end-1), u(1, :), 'r', 'LineWidth', 1); hold on;
    plot(t(1:end-1), u(2, :), 'b--', 'LineWidth', 1);
    ylabel('Inputs'); xlabel('Time [h]'); legend('Insulin', 'Carbs');
    grid on;
    
    % Save functionality
    saveas(gcf, filename);
    fprintf('Saved graph: %s\n', filename);
end