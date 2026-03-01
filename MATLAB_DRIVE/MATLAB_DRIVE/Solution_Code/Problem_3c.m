% Problem 3c: GP-MRAC for Setpoint Stabilization + AutoSave
clear; close all; clc;

% --- Parameters ---
l_pen = 10; g = 9.81; T = 0.01; N = 2000;
len_scale = 1; sigma_n = 0.01; MaxData = 10;

x = zeros(2, N+1); x(:, 1) = [1; 0];
xr = [1.5; 0]; % Fixed Setpoint
K = [36, 12];

GP_X = []; GP_Y = [];
u_hist = zeros(1, N); t = (0:N) * T;
mu_GP_hist = zeros(1, N);

% --- Simulation ---
for k = 1:N
    x_k = x(:, k);
    
    % 1. GP Estimation
    if isempty(GP_X), mu_d = 0; 
    else
        n_d = size(GP_X, 2);
        Ks = zeros(n_d, 1);
        for i = 1:n_d, diff = GP_X(:,i)-x_k; Ks(i)=exp(-(diff'*diff)/(2*len_scale^2)); end
        K_mat = zeros(n_d, n_d);
        for i = 1:n_d, for j = 1:n_d, d2=GP_X(:,i)-GP_X(:,j); K_mat(i,j)=exp(-(d2'*d2)/(2*len_scale^2)); end, end
        mu_d = Ks' * ((K_mat + sigma_n^2*eye(n_d)) \ GP_Y');
    end
    mu_GP_hist(k) = mu_d;
    
    % 2. Control (Wrong Model + GP Correction)
    f_hat_2 = -(g/l_pen)*sin(x_k(1)) + 30*cos(x_k(1)); % Mismatch
    v_rm = 0 - K * (x_k - xr);
    u_val = -f_hat_2 + v_rm - mu_d;
    u_hist(k) = u_val;
    
    % 3. True System Update
    f_true = [x_k(2); -(g/l_pen)*sin(x_k(1))];
    x(:, k+1) = x_k + T * (f_true + [0;1]*u_val);
    
    % 4. GP Update
    acc_meas = (x(2, k+1) - x_k(2)) / T;
    target_err = acc_meas - (f_hat_2 + u_val);
    GP_X = [GP_X, x_k]; GP_Y = [GP_Y, target_err];
    if size(GP_X, 2) > MaxData, GP_X(:,1)=[]; GP_Y(1)=[]; end
end

% --- Plotting ---
figure('Name', 'Problem 3c: GP Stabilization');
subplot(2,1,1); plot(t, x(1,:), 'LineWidth', 1.5); hold on; yline(xr(1), 'r--');
title('GP-MRAC Stabilization'); legend('x_1', 'Ref'); grid on;
subplot(2,1,2); plot(t(1:end-1), mu_GP_hist, 'm'); hold on;
plot(t(1:end-1), -30*cos(x(1, 1:end-1)), 'g--');
title('Uncertainty Learning'); legend('GP Est', 'True Error'); grid on;

saveas(gcf, 'Problem3c_GP_Stabilization.png');
fprintf('Graph saved: Problem3c_GP_Stabilization.png\n');