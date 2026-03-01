% Problem 3a
% Topic: GP-MRAC (Full Model, Setpoint)
%
% Student Name: Keisuke Nishioka
% Matriculation Number: 10081049

clear; close all; clc;

% -------------------------------------------------------------------------
% 1. Parameters
% -------------------------------------------------------------------------
l_len = 10;      % Pendulum length [m]
g = 9.81;    % Gravity [m/s^2]
T = 0.01;    % Sampling time [s]
N = 2000;    % Samples

% Desired Poles
% Characteristic Eq: s^2 + k2*s + k1 = 0
% Desired: (s+6)^2 = s^2 + 12s + 36 = 0
% => k1 = 36, k2 = 12
k1 = 36;
k2 = 12;
K_gain = [k1, k2];

fprintf('Problem 3a Results:\n');
fprintf('Controller Gains: k1 = %.2f, k2 = %.2f\n', k1, k2);

% Analytical Control Input u(x):
% u = (g/l)*sin(x1) - k1*(x1 - xr1) - k2*(x2 - xr2)
% Since xr = [0;0], u = (g/l)*sin(x1) - k1*x1 - k2*x2
fprintf('Control Law: u = (g/l)*sin(x1) - %.2f*x1 - %.2f*x2\n', k1, k2);

% -------------------------------------------------------------------------
% 2. Simulation
% -------------------------------------------------------------------------
x0 = [1; 0];
x = zeros(2, N+1);
x(:, 1) = x0;
t = (0:N) * T;
u_hist = zeros(1, N);

xr = [0; 0]; % Setpoint

for k = 1:N
    xk = x(:, k);
    
    % Control Law
    % Feedback Linearization + PD
    % u cancels gravity term
    u_val = (g/l)*sin(xk(1)) - K_gain * (xk - xr);
    
    u_hist(k) = u_val;
    
    % System Dynamics (True)
    % dx1 = x2
    % dx2 = -g/l sin(x1) + u
    
    dx1 = xk(2);
    dx2 = -(g/l)*sin(xk(1)) + u_val;
    
    % Euler Discretization
    x(:, k+1) = xk + T * [dx1; dx2];
end

% -------------------------------------------------------------------------
% 3. Plotting
% -------------------------------------------------------------------------
figure('Name', 'Problem 3a: Setpoint Stabilization');
subplot(2,1,1);
plot(t, x(1,:), 'LineWidth', 1.5); hold on;
plot(t, x(2,:), 'LineWidth', 1.5);
yline(0, 'k--');
legend('x_1 (Angle)', 'x_2 (Velocity)', 'Target');
title('State Trajectories'); grid on; ylabel('States');

subplot(2,1,2);
plot(t(1:end-1), u_hist, 'r', 'LineWidth', 1.5);
title('Control Input u'); grid on; xlabel('Time [s]'); ylabel('Voltage [V]');
