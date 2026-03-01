% Problem 3c
% Topic: GP-MRAC (Imperfect Model, Setpoint)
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

% GP Hyperparameters
l_gp = 1; % Length scale
sigma_eta2 = 1; % Assuming sigma_f^2 = 1 (not specified, usually 1 or optimized)
sigma_n = 1e-4; % Noise variance (small for simulation)

% Controller Gains
K_gain = [36, 12];

% Memory Size for GP
M = 10;

% -------------------------------------------------------------------------
% 2. Simulation
% -------------------------------------------------------------------------
x0 = [1; 0];
xr_val = [0; 0]; % Setpoint

x = zeros(2, N+1);
x(:, 1) = x0;
t = (0:N) * T;
u_hist = zeros(1, N);

% GP Data Buffer
GP_X = []; % Inputs (State x)
GP_Y = []; % Targets (Model Error Delta)

% Adaptive term
v_ad = 0;

fprintf('Simulating GP-MRAC (Problem 3c)...\n');

for k = 1:N
    xk = x(:, k);
    
    % 1. Estimate Mismatch using GP (if enough data)
    if k > 1
        % Prediction point: current state xk
        % We only learn Delta for the 2nd equation (dx2)
        % Delta(x) = f2_true - f2_est
        % Input to GP: xk (2D)
        
        if ~isempty(GP_X)
            % Use last M points
            n_pts = size(GP_X, 2);
            idx_start = max(1, n_pts - M + 1);
            X_train = GP_X(:, idx_start:end);
            Y_train = GP_Y(:, idx_start:end);
            
            % GP Mean Prediction
            % k_star = Kernel(X_train, xk)
            % K_mat = Kernel(X_train, X_train)
            % mu = k_star' * inv(K_mat + sigma*I) * Y_train'
            
            K_mat = Km(X_train, X_train, sigma_eta2, l_gp) + sigma_n^2 * eye(size(X_train, 2));
            k_star = Km(X_train, xk, sigma_eta2, l_gp);
            
            % Solve linear system instead of inv
            alpha = K_mat \ Y_train';
            v_ad = k_star' * alpha;
        else
            v_ad = 0;
        end
    else
        v_ad = 0;
    end
    
    % 2. Control Law
    % u = ( -f_est + dxr2 - K*e - v_ad ) / g_est
    % f_est = -g/l sin(x1) (Nominal Model)
    % g_est = 1
    % dxr2 = 0 (setpoint)
    
    f_est = -(g/l)*sin(xk(1));
    g_est = 1;
    
    u_val = ( -f_est + 0 - K_gain * (xk - xr_val) - v_ad ) / g_est;
    u_hist(k) = u_val;
    
    % 3. System Evolution (True Dynamics with Mismatch)
    % dx1 = x2
    % dx2 = -g/l sin(x1) + 30*cos(x1) + u
    dx1 = xk(2);
    dx2 = -(g/l)*sin(xk(1)) + 30*cos(xk(1)) + u_val;
    
    x_next = xk + T * [dx1; dx2];
    x(:, k+1) = x_next;
    
    % 4. Collect Data for GP
    % Measured change: (x2_next - x2_k)/T
    % Expected change (est model): f_est + g_est * u
    % Error sample y_gp = Measured - Expected
    
    meas_dx2 = (x_next(2) - xk(2)) / T;
    exp_dx2 = f_est + g_est * u_val;
    
    delta_sample = meas_dx2 - exp_dx2;
    
    % Add to buffer
    GP_X = [GP_X, xk];
    GP_Y = [GP_Y, delta_sample];
    
end

% -------------------------------------------------------------------------
% 3. Plotting
% -------------------------------------------------------------------------
figure('Name', 'Problem 3c: GP-MRAC Setpoint');
subplot(2,1,1);
plot(t, x(1,:), 'LineWidth', 1.5); hold on;
plot(t, x(2,:), 'LineWidth', 1.5);
yline(0, 'k--');
legend('x_1', 'x_2', 'Target');
title('State Trajectories (GP-MRAC)'); grid on;

subplot(2,1,2);
plot(t(1:end-1), u_hist, 'LineWidth', 1.5);
title('Control Input'); grid on; xlabel('Time [s]');

% -------------------------------------------------------------------------
% Kernel Function
% -------------------------------------------------------------------------
function K_mat = Km(X1, X2, sig2, l)
    % X1: n_dim x N1
    % X2: n_dim x N2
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
