% Problem 3a: GP-MRAC - Baseline Control (Full Model Knowledge) + AutoSave
clear; close all; clc;

% --- 1. System Parameters ---
l = 10;         % Length [m]
g = 9.81;       % Gravity [m/s^2]
x0 = [1; 0];    % Initial condition [rad; rad/s]
T = 0.01;       % Sampling time [s]
N = 2000;       % Number of samples (20 seconds)

% --- 2. Controller Design ---
% 目標: 誤差ダイナミクス行列 [0 1; -k1 -k2] の固有値を -6 にする
% 特性方程式: det(sI - A_err) = s^2 + k2*s + k1 = 0
% 希望する特性方程式: (s + 6)^2 = s^2 + 12s + 36 = 0
% 係数比較により:
k1 = 36;
k2 = 12;
K = [k1, k2];

fprintf('Designed Gains: k1 = %.2f, k2 = %.2f\n', k1, k2);

% --- 3. Simulation (Euler Method) ---
x = zeros(2, N+1);
x(:, 1) = x0;
u_hist = zeros(1, N);
t = (0:N) * T;

for k = 1:N
    x_k = x(:, k);
    x1 = x_k(1);
    x2 = x_k(2);
    
    % True Dynamics f(x) and g(x)
    f_x = [x2; -(g/l)*sin(x1)];
    g_x = [0; 1];
    
    % Reference Dynamics (Equilibrium at 0)
    x_r = [0; 0];
    
    % Control Law (Feedback Linearization + PD)
    % u = (g/l)*sin(x1) - k1*x1 - k2*x2
    u_val = (g/l)*sin(x1) - K * (x_k - x_r);
    u_hist(k) = u_val;
    
    % Euler Integration
    x_dot = f_x + g_x * u_val;
    x(:, k+1) = x_k + T * x_dot;
end

% --- 4. Plotting & Auto-Save ---
figure('Name', 'Problem 3a: Baseline Control');
subplot(2,1,1);
plot(t, x(1,:), 'LineWidth', 2); hold on;
plot(t, x(2,:), '--', 'LineWidth', 2);
legend('Angle x_1 (rad)', 'Velocity x_2 (rad/s)');
title('State Trajectories (Problem 3a)'); grid on;
xlabel('Time [s]');

subplot(2,1,2);
plot(t(1:end-1), u_hist, 'r', 'LineWidth', 1.5);
title('Control Input u'); grid on;
xlabel('Time [s]');

% 【自動保存】
saveas(gcf, 'Problem3a_Baseline.png');
fprintf('Graph saved: Problem3a_Baseline.png\n');