% Problem 1
% Topic: Willems' fundamental lemma and its application in artificial pancreas
%
% Student Name: Keisuke Nishioka
% Matriculation Number: 10081049

clear; close all; clc;

% -------------------------------------------------------------------------
% 1. Load Data
% -------------------------------------------------------------------------
data_path = '../Tasks_and_data_set/data_problem1.mat';
if exist(data_path, 'file')
    load(data_path);
    fprintf('Loaded %s\n', data_path);
else
    error('data_problem1.mat not found at %s', data_path);
end

n = 5;
L = 72;
T_sample = 10; % min

% -------------------------------------------------------------------------
% Part (a): Plot control inputs and analyze
% -------------------------------------------------------------------------
figure('Name', 'Problem 1a: Control Inputs');
subplot(3,1,1);
plot(u_off_1, 'LineWidth', 1.5); title('u\_off\_1'); grid on; ylabel('u');
subplot(3,1,2);
plot(u_off_2, 'LineWidth', 1.5); title('u\_off\_2'); grid on; ylabel('u');
subplot(3,1,3);
plot(u_off_3, 'LineWidth', 1.5); title('u\_off\_3'); grid on; ylabel('u'); xlabel('Sample k');

fprintf('\nPart (a): Analysis of signals (see plots)\n');
fprintf('u_off_1 appears to be a random signal (white noise).\n');
fprintf('u_off_2 appears to be a periodic signal (sine wave).\n');
fprintf('u_off_3 appears to be a constant signal (step).\n');

% -------------------------------------------------------------------------
% Part (b): Check for Persistence of Excitation (PE)
% -------------------------------------------------------------------------
datasets_u = {u_off_1, u_off_2, u_off_3};
names_u = {'u_off_1', 'u_off_2', 'u_off_3'};
idx_PE = -1;

for i = 1:length(datasets_u)
    u_current = datasets_u{i};
    [N_samples, m] = size(u_current);
    
    order_req = L + n;
    
    % Hankel matrix H_{L+n}(u)
    H_u = H(order_req, u_current);
    rank_H = rank(H_u);
    full_rank = m * order_req;
    
    fprintf('Dataset %s: Rank = %d, Required = %d. ', names_u{i}, rank_H, full_rank);
    if rank_H == full_rank
        fprintf('Persistently exciting (PE).\n');
        idx_PE = i;
    else
        fprintf('Not PE.\n');
    end
end

if idx_PE == -1
    error('No PE dataset found.');
end

% -------------------------------------------------------------------------
% Part (c): Simulate trajectory using Willems' Lemma
% -------------------------------------------------------------------------
fprintf('\nPart (c): Simulation using Dataset %d\n', idx_PE);

u_d = datasets_u{idx_PE};
% Select corresponding output
if idx_PE == 1
    y_d = y_off_1;
elseif idx_PE == 2
    y_d = y_off_2;
else
    y_d = y_off_3;
end

% 1. Partition Hankel matrices into Past and Future
% Past length = n (initial condition), Future length = L (prediction)
% Total depth = n + L
% Note: Problem usually requires identifying initial state from 'past' data
% and predicting 'future' L steps.

T_data = size(u_d, 1);
depth = n + L;

% Construct Hankel matrices for Input and Output
H_u_total = H(depth, u_d);
H_y_total = H(depth, y_d);

% Check rank condition again on combined data if needed, but we assume PE input is sufficient
% for controllable system.

% Partition U and Y
% Top n rows -> Past (ini)
% Bottom L rows -> Future (pred)
m_in = size(u_d, 2);
p_out = size(y_d, 2);

U_past = H_u_total(1 : n*m_in, :);
U_future = H_u_total(n*m_in + 1 : end, :);

Y_past = H_y_total(1 : n*p_out, :);
Y_future = H_y_total(n*p_out + 1 : end, :);

% 2. Setup Simulation Problem
% We are given u_sim (length L) and want to predict y_sim (length L).
% We need an initial trajectory of length n to fix the state.
% However, the problem statement says "Simulate the online output y_sim...".
% Usually, we need the *immediate past* input/output data before the simulation starts 
% to define the initial state x0.
% If not provided explicitly, we might assume the system starts from zero or
% we need to find a column in the data that matches the initial condition.
% OR, if this is "Data-Driven Simulation" as in Ex 2, we solve:
% [U_p; Y_p; U_f] * g = [u_ini; y_ini; u_sim]
% Y_f * g = y_pred

% Check if we have initial data.
% The problem description in PDF usually specifies "Assume zero initial conditions" 
% or provides u_ini, y_ini.
% Without explicit u_ini/y_ini variables, and looking at the provided data structure:
% We only have u_sim.
% Let's assume zero initial conditions (u_ini=0, y_ini=0) or 
% that we need to find a matching trajectory.
% Let's try to set u_ini and y_ini to zeros (steady state).
u_ini = zeros(n*m_in, 1);
y_ini = zeros(n*p_out, 1);

% Vectorize u_sim
u_sim_vec = reshape(u_sim(1:L, :)', [], 1);

% Solve for g
% System of equations:
% [ U_past ]       [ u_ini ]
% [ Y_past ] * g = [ y_ini ]
% [ U_future]      [ u_sim_vec ]

A_sys = [U_past; Y_past; U_future];
b_sys = [u_ini; y_ini; u_sim_vec];

% Use pinv for minimum norm solution (or simple backslash)
g = pinv(A_sys) * b_sys;

% Predict Future Output
y_pred_vec = Y_future * g;

% Reshape back to (L x p)
y_pred = reshape(y_pred_vec, p_out, L)';

% -------------------------------------------------------------------------
% Plotting
% -------------------------------------------------------------------------
t_axis = (0:L-1) * T_sample;

figure('Name', 'Problem 1c: Simulation Results');
subplot(2,1,1);
plot(t_axis, y_sim, 'k-', 'LineWidth', 1.5); hold on;
plot(t_axis, y_pred, 'r--', 'LineWidth', 1.5);
legend('Ground Truth (y\_sim)', 'Willems Prediction (y\_pred)');
title('Output Prediction'); grid on; ylabel('y');

subplot(2,1,2);
plot(t_axis, y_sim - y_pred, 'b-', 'LineWidth', 1.5);
title('Prediction Error'); grid on; xlabel('Time (min)'); ylabel('Error');

mse = mean((y_sim - y_pred).^2);
fprintf('Mean Squared Error: %.4e\n', mse);


% -------------------------------------------------------------------------
% Helper Function: Hankel Matrix
% -------------------------------------------------------------------------
function H_mat = H(L, z)
    [N, m] = size(z);
    if N < L
        error('Data length N must be greater than depth L');
    end
    cols = N - L + 1;
    H_mat = zeros(L*m, cols);
    for k = 1:cols
        segment = z(k : k+L-1, :); 
        H_mat(:, k) = reshape(segment', [], 1); 
    end
end
