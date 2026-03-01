% Problem 3b
% Topic: GP-MRAC (Full Model, Van der Pol Tracking)
%
% Student Name: Keisuke Nishioka
% Matriculation Number: 10081049

clear; close all; clc;

% -------------------------------------------------------------------------
% 1. Parameters
% -------------------------------------------------------------------------
l_len = 10;
g = 9.81;
T = 0.01;
N = 2000;
mu = 1.5;

% Controller Gains (Same as 3a)
k1 = 36;
k2 = 12;
K_gain = [k1, k2];

% -------------------------------------------------------------------------
% 2. Simulation
% -------------------------------------------------------------------------
x0 = [1; 0];
xr0 = [1.5; 0];

x = zeros(2, N+1);
xr = zeros(2, N+1);

x(:, 1) = x0;
xr(:, 1) = xr0;

t = (0:N) * T;
u_hist = zeros(1, N);

for k = 1:N
    xk = x(:, k);
    xrk = xr(:, k);
    
    % Reference Dynamics (Van der Pol)
    % dxr1 = xr2
    % dxr2 = mu*(1 - xr1^2)*xr2 - xr1
    dxr1 = xrk(2);
    dxr2 = mu*(1 - xrk(1)^2)*xrk(2) - xrk(1);
    
    % Euler Step for Reference
    xr(:, k+1) = xrk + T * [dxr1; dxr2];
    
    % Control Law (Tracking)
    % u = (g/l)*sin(x1) + dxr2 - K*(x - xr)
    % Note: We use dxr2 (acceleration of ref) for feedforward
    
    u_val = (g/l)*sin(xk(1)) + dxr2 - K_gain * (xk - xrk);
    u_hist(k) = u_val;
    
    % System Dynamics
    dx1 = xk(2);
    dx2 = -(g/l)*sin(xk(1)) + u_val;
    
    x(:, k+1) = xk + T * [dx1; dx2];
end

% -------------------------------------------------------------------------
% 3. Plotting
% -------------------------------------------------------------------------
figure('Name', 'Problem 3b: Van der Pol Tracking');
subplot(2,1,1);
plot(t, x(1,:), 'b', 'LineWidth', 1.5); hold on;
plot(t, xr(1,:), 'g--', 'LineWidth', 1.5);
legend('x_1 (System)', 'x_{r1} (Reference)');
title('Position Tracking'); grid on; ylabel('Angle');

subplot(2,1,2);
plot(t, x(2,:), 'b', 'LineWidth', 1.5); hold on;
plot(t, xr(2,:), 'g--', 'LineWidth', 1.5);
legend('x_2 (System)', 'x_{r2} (Reference)');
title('Velocity Tracking'); grid on; xlabel('Time [s]'); ylabel('Velocity');
