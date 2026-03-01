% Problem 2
% Topic: Data Informativity, System ID, LQR, Stabilization
%
% Student Name: Keisuke Nishioka
% Matriculation Number: 10081049

clear; close all; clc;

% -------------------------------------------------------------------------
% 0. Toolbox Setup Check
% -------------------------------------------------------------------------
if exist('yalmip', 'file') ~= 2
    fprintf('YALMIP not found in path. Checking for setup script...\n');
    setup_script_path = fullfile(fileparts(pwd), 'setup_tools.m');
    if exist(setup_script_path, 'file')
        fprintf('Running setup_tools.m...\n');
        run(setup_script_path);
    else
        warning('YALMIP not found and setup_tools.m not found. Please install YALMIP and SeDuMi.');
    end
else
    fprintf('YALMIP found in path.\n');
end

% -------------------------------------------------------------------------
% 1. Load Data
% -------------------------------------------------------------------------
data_path = '../Tasks_and_data_set/data_problem2.mat';
if exist(data_path, 'file')
    load(data_path);
    fprintf('Loaded %s\n', data_path);
else
    error('data_problem2.mat not found at %s', data_path);
end

datasets = {
    struct('u', u_off_1, 'x', x_off_1, 'name', 'Dataset 1'),
    struct('u', u_off_2, 'x', x_off_2, 'name', 'Dataset 2'),
    struct('u', u_off_3, 'x', x_off_3, 'name', 'Dataset 3')
};

n = size(x_off_1, 2); % State dimension
m = size(u_off_1, 2); % Input dimension

% -------------------------------------------------------------------------
% Part (a): Check Informativity for System ID
% -------------------------------------------------------------------------
fprintf('\n--- Part (a): Informativity for System Identification ---\n');

A_identified = [];
B_identified = [];
valid_sysid_idx = [];

for i = 1:length(datasets)
    u_data = datasets{i}.u;
    x_data = datasets{i}.x;
    T = size(u_data, 1);
    
    U_minus = u_data';          % m x T
    X_minus = x_data(1:T, :)';  % n x T
    X_plus  = x_data(2:end, :)';% n x T
    
    W_minus = [U_minus; X_minus];
    rank_W = rank(W_minus);
    required_rank = m + n;
    
    fprintf('%s: Rank([U; X]) = %d, Required = %d. ', datasets{i}.name, rank_W, required_rank);
    
    if rank_W == required_rank
        fprintf('Informative for SysID.\n');
        valid_sysid_idx = [valid_sysid_idx, i];
        
        AB = X_plus * pinv(W_minus);
        if isempty(A_identified)
            B_identified = AB(:, 1:m);
            A_identified = AB(:, m+1:end);
            fprintf('Identified System Matrices from %s:\n', datasets{i}.name);
            disp('A = '); disp(A_identified);
            disp('B = '); disp(B_identified);
        end
    else
        fprintf('Not informative for SysID.\n');
    end
end

% -------------------------------------------------------------------------
% Part (b): Check Informativity for Stabilization
% -------------------------------------------------------------------------
fprintf('\n--- Part (b): Informativity for Stabilization (Rank Condition) ---\n');

valid_stab_idx = [];

for i = 1:length(datasets)
    u_data = datasets{i}.u;
    x_data = datasets{i}.x;
    T = size(u_data, 1);
    
    X_minus = x_data(1:T, :)';
    rank_X = rank(X_minus);
    
    fprintf('%s: Rank(X_-) = %d, Required = %d. ', datasets{i}.name, rank_X, n);
    
    if rank_X == n
        fprintf('Potentially informative for stabilization (Rank condition met).\n');
        valid_stab_idx = [valid_stab_idx, i];
    else
        fprintf('Not informative (Rank condition failed).\n');
    end
end

% -------------------------------------------------------------------------
% Part (c): Data-Driven Stabilization (LMI)
% -------------------------------------------------------------------------
fprintf('\n--- Part (c): Data-Driven Stabilization Design ---\n');

% Use Dataset 3 (usually the longest/richest one is best) or the last valid one
if isempty(valid_stab_idx)
    warning('No dataset valid for stabilization. Using Dataset 3 for code structure.');
    idx_use = 3;
else
    idx_use = valid_stab_idx(end);
end

fprintf('Using %s for stabilization design.\n', datasets{idx_use}.name);

u_train = datasets{idx_use}.u'; % m x T
x_train = datasets{idx_use}.x'; % n x (T+1)
T_train = size(u_train, 2);

% Hankel-like matrices (Depth 1)
Hu  = u_train;          % U_-
Hx  = x_train(:, 1:T_train);  % X_-
Hxp = x_train(:, 2:end);      % X_+

% Setup YALMIP
try
    % Check for YALMIP
    if exist('sdpvar', 'file')
        sdpopt = sdpsettings('solver','sedumi','verbose',0);
        
        % Variables
        % K = Y * Q_inv
        % Closed loop matrix A+BK -> (A+BK)Q = AQ + BY
        % LMI: [Q  (AQ+BY)'; (AQ+BY)  Q] > 0 for stability (discrete time Schur)
        % Data-driven: A+BK = X_+ * pinv([U;X]) * [Y; Q] ... 
        % Willems form:
        % Find Theta (T x n) such that:
        % Q = X_- * Theta > 0 (symmetric)
        % [ Q          (X_+ * Theta)' ]
        % [ X_+ * Theta       Q       ] > 0
        % Controller K = (U_- * Theta) * Q^-1
        
        Theta = sdpvar(T_train, n);
        Q = sdpvar(n, n, 'symmetric');
        
        % Constraints
        % 1. Q = X_- * Theta
        % 2. LMI for stability
        
        % Note: Hx * Theta should be symmetric and positive definite (= Q)
        C1 = (Q == Hx * Theta);
        C2 = (Q >= 1e-6 * eye(n)); % Strictly positive definite
        
        % Schur complement for discrete stability:
        % P - (A+BK)P(A+BK)' > 0
        % Let P = Q^-1. Q - (A+BK)Q Q^-1 Q (A+BK)' > 0 ? No.
        % Standard LMI: [Q  (A Q + B Y)'; ... Q] > 0
        % Data mapping: A Q + B Y = [B A] * [Y; Q] = X_+ * pinv([U_-; X_-]) * [Y; Q]
        % Exact data driven form (De Persis & Tesi):
        % Q = Hx * Theta
        % Y = Hu * Theta
        % [ Q    (Hxp * Theta)' ]
        % [ Hxp * Theta    Q    ] >= 0
        
        LMI = [ [Q, (Hxp * Theta)'; (Hxp * Theta), Q] >= 1e-6 * eye(2*n) ];
        
        Constraints = [C1, C2, LMI];
        
        fprintf('Solving LMI...\n');
        sol = optimize(Constraints, [], sdpopt);
        
        if sol.problem == 0
            fprintf('LMI Solved successfully.\n');
            Q_val = value(Q);
            Theta_val = value(Theta);
            
            % Controller K = Y * Q^-1 = (Hu * Theta) * Q^-1
            Y_val = Hu * Theta_val;
            K = Y_val / Q_val;
            
            fprintf('Designed Controller K:\n');
            disp(K);
            
            % Verify stability
            if ~isempty(A_identified) && ~isempty(B_identified)
                eig_cl = eig(A_identified + B_identified * K);
                fprintf('Closed-loop eigenvalues (using identified model):\n');
                disp(eig_cl);
                if all(abs(eig_cl) < 1)
                    fprintf('System is STABLE.\n');
                else
                    fprintf('System is UNSTABLE.\n');
                end
            end
        else
            fprintf('LMI failed. Problem code: %d\n', sol.problem);
            disp(sol.info);
        end
        
    else
        warning('YALMIP not found. Skipping LMI solution.');
 catch ME
        warning('Error during LMI solution: %s', ME.message);
    end
end

% -------------------------------------------------------------------------
% Part (f): Stabilization with Noisy Data
% -------------------------------------------------------------------------
fprintf('\n--- Part (f): Stabilization with Noisy Data ---\n');

% Add noise to training data
noise_level = 0.05; % 5% noise
x_train_noisy = x_train + noise_level * randn(size(x_train));

% Construct noisy Hankel matrices
Hx_noisy = x_train_noisy(:, 1:T_train);
Hxp_noisy = x_train_noisy(:, 2:end);

if exist('sdpvar', 'file')
    try
        Theta_n = sdpvar(T_train, n);
        Q_n = sdpvar(n, n, 'symmetric');
        
        % LMI with noisy data
        % We use the same structure, just different data
        % Note: Ideally we should use robust LMI, but standard LMI on noisy data 
        % is often requested to show robustness (or lack thereof).
        
        C1_n = (Q_n == Hx_noisy * Theta_n);
        C2_n = (Q_n >= 1e-6 * eye(n));
        LMI_n = [ [Q_n, (Hxp_noisy * Theta_n)'; (Hxp_noisy * Theta_n), Q_n] >= 1e-6 * eye(2*n) ];
        
        sol_n = optimize([C1_n, C2_n, LMI_n], [], sdpopt);
        
        if sol_n.problem == 0
            fprintf('Noisy LMI Solved.\n');
            K_noisy = (Hu * value(Theta_n)) / value(Q_n);
            
            % Simulate with K_noisy on "True" System (A_identified)
            if ~isempty(A_identified)
                T_sim = 50;
                x_sim = zeros(n, T_sim+1);
                x_sim(:,1) = [100; 0]; % Initial Glucose High
                u_sim = zeros(m, T_sim);
                
                for k = 1:T_sim
                    u_k = K_noisy * x_sim(:,k);
                    u_sim(:,k) = u_k;
                    x_sim(:,k+1) = A_identified * x_sim(:,k) + B_identified * u_k;
                end
                
                % Plot Part (f)
                figure('Name', 'Problem 2f: Noisy Data Stabilization');
                subplot(2,1,1);
                plot(0:T_sim, x_sim(1,:), 'LineWidth', 1.5);
                title('Glucose Level (Noisy Design)'); grid on; ylabel('mg/dL');
                subplot(2,1,2);
                plot(0:T_sim-1, u_sim, 'LineWidth', 1.5);
                title('Control Inputs'); grid on; legend('u1', 'u2');
                
                % Check Stability
                if abs(x_sim(1,end)) < 1e-2
                    fprintf('Controller from noisy data is STILL STABILIZING.\n');
                else
                    fprintf('Controller from noisy data is NOT stabilizing.\n');
                end
                
                % -------------------------------------------------------------------------
                % Part (l): Physical Plausibility
                % -------------------------------------------------------------------------
                fprintf('\n--- Part (l): Physical Plausibility ---\n');
                min_u = min(u_sim(:));
                if min_u < -1e-6
                    fprintf('Inputs are NEGATIVE (min = %.4f). Not physically plausible.\n', min_u);
                else
                    fprintf('Inputs are positive. Physically plausible.\n');
                end
                
                % -------------------------------------------------------------------------
                % Part (m): Insulin Only Control
                % -------------------------------------------------------------------------
                fprintf('\n--- Part (m): Insulin Only Control ---\n');
                % Assuming u1 is Insulin, u2 is Carbs (or vice versa)
                % We turn off u2 (Carbohydrate)
                
                x_sim_ins = zeros(n, T_sim+1);
                x_sim_ins(:,1) = [100; 0];
                u_sim_ins = zeros(m, T_sim);
                
                for k = 1:T_sim
                    u_k = K_noisy * x_sim_ins(:,k);
                    u_k(2) = 0; % Turn off second input
                    u_sim_ins(:,k) = u_k;
                    x_sim_ins(:,k+1) = A_identified * x_sim_ins(:,k) + B_identified * u_k;
                end
                
                figure('Name', 'Problem 2m: Insulin Only');
                subplot(2,1,1);
                plot(0:T_sim, x_sim_ins(1,:), 'r', 'LineWidth', 1.5);
                title('Glucose Level (Insulin Only)'); grid on;
                subplot(2,1,2);
                plot(0:T_sim-1, u_sim_ins, 'LineWidth', 1.5);
                title('Control Inputs'); grid on; legend('u1', 'u2=0');
                
                if abs(x_sim_ins(1,end)) < 10
                    fprintf('Closed-loop system is STILL STABLE (Glucose reduces).\n');
                else
                    fprintf('Closed-loop system is UNSTABLE.\n');
                end
                
            end
        else
            fprintf('Noisy LMI failed.\n');
        end
    catch ME
        warning('Error in Part f/l/m: %s', ME.message);
    end
end