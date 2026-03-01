% Problem 1: Willems' Fundamental Lemma (Auto-Save Graphs Version)
clear; close all; clc;

% -------------------------------------------------------------------------
% 1. Load and Fix Data Orientation
% -------------------------------------------------------------------------
data_path = 'data_problem1.mat';
if exist(data_path, 'file')
    load(data_path);
else
    try
        load('Tasks_and_data_set/data_problem1.mat');
    catch
        error('data_problem1.mat not found.');
    end
end

% データ転置処理 (横長 2xN -> 縦長 Nx2)
vars_to_fix = {'u_off_1', 'u_off_2', 'u_off_3', ...
               'y_off_1', 'y_off_2', 'y_off_3', ...
               'u_sim', 'y_sim', 'u_'};
for k = 1:length(vars_to_fix)
    v_name = vars_to_fix{k};
    if exist(v_name, 'var')
        val = eval(v_name);
        if size(val, 1) < size(val, 2)
            assignin('base', v_name, val');
        end
    end
end

n = 5; L = 72; T_step = 10; 

% -------------------------------------------------------------------------
% Part (a): Plot control inputs and analyze
% -------------------------------------------------------------------------
figure('Name', 'Problem 1a: Control Inputs');
subplot(3,1,1); plot(u_off_1, 'LineWidth', 1.5); title('u\_off\_1 (Random/Noise)'); grid on;
subplot(3,1,2); plot(u_off_2, 'LineWidth', 1.5); title('u\_off\_2 (Periodic)'); grid on;
subplot(3,1,3); plot(u_off_3, 'LineWidth', 1.5); title('u\_off\_3 (Step/Constant)'); grid on; xlabel('Sample k');

% 【追加機能】グラフの自動保存
saveas(gcf, 'Problem1_Inputs.png');
fprintf('Graph saved: Problem1_Inputs.png\n');

% -------------------------------------------------------------------------
% Part (b): Check for Persistence of Excitation (PE)
% -------------------------------------------------------------------------
datasets_u = {u_off_1, u_off_2, u_off_3};
names_u = {'u_off_1', 'u_off_2', 'u_off_3'};
order_req = L + n; 
idx_PE = -1;

fprintf('\n--- Part (b) PE Check ---\n');
for i = 1:length(datasets_u)
    u_current = datasets_u{i};
    [N_samples, m] = size(u_current);
    
    if N_samples < order_req
        continue;
    end
    
    H_u = H(order_req, u_current);
    if rank(H_u) == m * order_req
        fprintf('Dataset %s is PE.\n', names_u{i});
        idx_PE = i;
    end
end
if idx_PE == -1, error('No PE dataset found.'); end

% -------------------------------------------------------------------------
% Part (c): Simulate trajectory using Willems' Lemma
% -------------------------------------------------------------------------
fprintf('\n--- Part (c) Simulation ---\n');
u_d = datasets_u{idx_PE};
y_d = eval(['y_off_', num2str(idx_PE)]); 

if exist('u_', 'var'), u_online = u_;
elseif exist('u_sim', 'var'), u_online = u_sim;
else, error('Online input not found.'); end

depth = n + L;
H_u_total = H(depth, u_d);
H_y_total = H(depth, y_d);
m_in = size(u_d, 2); p_out = size(y_d, 2);

U_past   = H_u_total(1 : n*m_in, :);
U_future = H_u_total(n*m_in + 1 : end, :);
Y_past   = H_y_total(1 : n*p_out, :);
Y_future = H_y_total(n*p_out + 1 : end, :);

u_ini = zeros(n*m_in, 1);
y_ini = zeros(n*p_out, 1);
u_future_vec = reshape(u_online(1:L, :)', [], 1);

A_sys = [U_past; Y_past; U_future];
b_sys = [u_ini; y_ini; u_future_vec];

g = pinv(A_sys) * b_sys;
y_pred = reshape((Y_future * g), p_out, L)';

t_hours = (0:L-1) * (T_step / 60);

figure('Name', 'Problem 1c: Simulation Results');
plot(t_hours, y_sim, 'k-', 'LineWidth', 1.5); hold on;
plot(t_hours, y_pred, 'r--', 'LineWidth', 2.0);
legend('True (y\_sim)', 'Predicted (Willems)');
xlabel('Time [h]'); ylabel('Blood Glucose Level');
title('Simulation using Willems Fundamental Lemma');
grid on;

mse = mean((y_sim - y_pred).^2);
fprintf('Mean Squared Error: %.4e\n', mse);

% 【追加機能】グラフの自動保存
saveas(gcf, 'Problem1_Simulation.png');
fprintf('Graph saved: Problem1_Simulation.png\n');

% -------------------------------------------------------------------------
% Helper Function
% -------------------------------------------------------------------------
function H_mat = H(L, z)
    [N, m] = size(z);
    cols = N - L + 1;
    H_mat = zeros(L*m, cols);
    for k = 1:cols
        segment = z(k : k+L-1, :); 
        H_mat(:, k) = reshape(segment', [], 1); 
    end
end