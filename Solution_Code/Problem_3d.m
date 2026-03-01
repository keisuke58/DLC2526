% Problem 3d
% Topic: GP-MRAC (Imperfect Model, Van der Pol Tracking)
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

% GP Hyperparameters
l_gp = 1; 
sigma_eta2 = 1; 
sigma_n = 1e-4; 
M = 10;

K_gain = [36, 12];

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

GP_X = [];
GP_Y = [];
v_ad = 0;

fprintf('Simulating GP-MRAC (Problem 3d)...\n');

for k = 1:N
    xk = x(:, k);
    xrk = xr(:, k);
    
    % Reference Dynamics
    dxr1 = xrk(2);
    dxr2 = mu*(1 - xrk(1)^2)*xrk(2) - xrk(1);
    xr(:, k+1) = xrk + T * [dxr1; dxr2];
    
    % GP Prediction
    if k > 1 && ~isempty(GP_X)
        n_pts = size(GP_X, 2);
        idx_start = max(1, n_pts - M + 1);
        X_train = GP_X(:, idx_start:end);
        Y_train = GP_Y(:, idx_start:end);
        
        K_mat = Km(X_train, X_train, sigma_eta2, l_gp) + sigma_n^2 * eye(size(X_train, 2));
        k_star = Km(X_train, xk, sigma_eta2, l_gp);
        
        alpha = K_mat \ Y_train';
        v_ad = k_star' * alpha;
    else
        v_ad = 0;
    end
    
    % Control Law
    f_est = -(g/l_len)*sin(xk(1));
    g_est = 1;
    
    % u = ( -f_est + dxr2 - K*e - v_ad ) / g_est
    u_val = ( -f_est + dxr2 - K_gain * (xk - xrk) - v_ad ) / g_est;
    u_hist(k) = u_val;
    
    % True Dynamics
    dx1 = xk(2);
    dx2 = -(g/l_len)*sin(xk(1)) + 30*cos(xk(1)) + u_val;
    
    x_next = xk + T * [dx1; dx2];
    x(:, k+1) = x_next;
    
    % Data Collection
    meas_dx2 = (x_next(2) - xk(2)) / T;
    exp_dx2 = f_est + g_est * u_val;
    delta_sample = meas_dx2 - exp_dx2;
    
    GP_X = [GP_X, xk];
    GP_Y = [GP_Y, delta_sample];
end

% -------------------------------------------------------------------------
% 3. Plotting
% -------------------------------------------------------------------------
figure('Name', 'Problem 3d: GP-MRAC Van der Pol');
subplot(2,1,1);
plot(t, x(1,:), 'b', 'LineWidth', 1.5); hold on;
plot(t, xr(1,:), 'g--', 'LineWidth', 1.5);
legend('x_1', 'x_{r1}');
title('Position Tracking'); grid on; ylabel('Angle');

subplot(2,1,2);
plot(t, x(2,:), 'b', 'LineWidth', 1.5); hold on;
plot(t, xr(2,:), 'g--', 'LineWidth', 1.5);
legend('x_2', 'x_{r2}');
title('Velocity Tracking'); grid on; xlabel('Time [s]'); ylabel('Velocity');

% -------------------------------------------------------------------------
% Kernel Function
% -------------------------------------------------------------------------
function K_mat = Km(X1, X2, sig2, l)
    N1 = size(X1, 2);
    N2 = size(X2, 2);
    K_mat = zeros(N1, N2);
    for i = 1:N1
        for j = 1:N2
            d = norm(X1(:,i) - X2(:,j))^2;
            K_mat(i,j) = sig2 * exp(-d / (2 * l^2));
        end
    end
end
