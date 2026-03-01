% Problem 3b: Tracking Van der Pol Oscillator (Full Model Knowledge) + AutoSave
clear; close all; clc;

% --- 1. System & Control Parameters ---
l = 10; g = 9.81; T = 0.01; N = 2000;
mu = 1.5; 

x = zeros(2, N+1); x(:, 1) = [1; 0];
xr = zeros(2, N+1); xr(:, 1) = [1.5; 0];
K = [36, 12]; 

% --- 2. Simulation Loop ---
u_hist = zeros(1, N);
t = (0:N) * T;

for k = 1:N
    x_k = x(:, k); xr_k = xr(:, k);
    
    % Reference Dynamics (Van der Pol)
    dxr1 = xr_k(2);
    dxr2 = mu * (1 - xr_k(1)^2) * xr_k(2) - xr_k(1);
    x_r_dot = [dxr1; dxr2];
    
    % Control Law
    f_x_2 = -(g/l) * sin(x_k(1));
    v = x_r_dot(2) - K * (x_k - xr_k); 
    u_val = -f_x_2 + v; 
    u_hist(k) = u_val;
    
    % Euler Integration
    f_sys = [x_k(2); -(g/l)*sin(x_k(1))];
    g_sys = [0; 1];
    x_dot = f_sys + g_sys * u_val;
    x(:, k+1) = x_k + T * x_dot;
    xr(:, k+1) = xr_k + T * x_r_dot;
end

% --- 3. Plotting & Auto-Save ---
figure('Name', 'Problem 3b: VdP Tracking');
subplot(2,1,1);
plot(t, x(1,:), 'b', 'LineWidth', 1.5); hold on;
plot(t, xr(1,:), 'r--', 'LineWidth', 1.5);
legend('System x_1', 'Reference x_1^r');
title('Position Tracking'); grid on; ylabel('Angle [rad]');
subplot(2,1,2);
plot(t, x(2,:), 'b', 'LineWidth', 1.5); hold on;
plot(t, xr(2,:), 'r--', 'LineWidth', 1.5);
legend('System x_2', 'Reference x_2^r');
title('Velocity Tracking'); grid on; ylabel('Velocity [rad/s]');
xlabel('Time [s]');

saveas(gcf, 'Problem3b_VdP_Tracking.png');
fprintf('Graph saved: Problem3b_VdP_Tracking.png\n');