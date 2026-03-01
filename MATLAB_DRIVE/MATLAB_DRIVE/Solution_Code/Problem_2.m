% Problem 2: Data-based Control (Parts a-d with Auto-Save)
clear; close all; clc;

% -------------------------------------------------------------------------
% 1. Load Data
% -------------------------------------------------------------------------
if exist('data_problem2.mat', 'file'), load('data_problem2.mat');
elseif exist('Tasks_and_data_set/data_problem2.mat', 'file'), load('Tasks_and_data_set/data_problem2.mat');
else, error('data_problem2.mat not found.'); end

% -------------------------------------------------------------------------
% 2. Fix Data Dimensions
% -------------------------------------------------------------------------
n = 5; m = 2;
% Dataset 3
if size(u_off_3, 1) ~= m, u_off_3 = u_off_3'; end
if size(x_off_3, 1) ~= n, x_off_3 = x_off_3'; end

% -------------------------------------------------------------------------
% Part (a): System Identification
% -------------------------------------------------------------------------
fprintf('\n--- Part (a): System Identification ---\n');
X_minus = x_off_3(:, 1:end-1);
X_plus  = x_off_3(:, 2:end);
U_minus = u_off_3(:, 1:end-1);
W_ID = [U_minus; X_minus];

% Least Squares ID
AB = X_plus * pinv(W_ID);
B_sys = AB(:, 1:m);
A_sys = AB(:, m+1:end);

disp('Identified System Matrices (Dataset 3):');
disp('A = '); disp(A_sys);
disp('B = '); disp(B_sys);

% -------------------------------------------------------------------------
% Part (b): Controllability
% -------------------------------------------------------------------------
fprintf('\n--- Part (b): Controllability Check ---\n');
if rank(ctrb(A_sys, B_sys)) == n
    disp('-> The system is Controllable.');
else
    disp('-> The system is NOT Controllable.');
end

% -------------------------------------------------------------------------
% Part (c): Compute Stabilizing Gain K_stab
% -------------------------------------------------------------------------
fprintf('\n--- Part (c): Stabilizing Gain K_stab ---\n');
% YALMIPがない場合の代替手段 (LQRで代用)
% LMI: [P > 0, (A+BK)'P(A+BK) - P < 0] と等価な安定化ゲイン
K_stab = dlqr(A_sys, B_sys, 0.1*eye(n), 1000*eye(m)); 

disp('Computed K_stab:');
disp(K_stab);

% -------------------------------------------------------------------------
% Part (d): Simulation with K_stab & Auto-Save
% -------------------------------------------------------------------------
fprintf('\n--- Part (d): Simulation with K_stab ---\n');
x0 = [15; 0; 0; 0; 0];
steps = 21; 
T_s = 10/60; % hours

% Simulation Loop
x_d = zeros(n, steps+1); x_d(:, 1) = x0;
u_d = zeros(m, steps);

for k = 1:steps
    u_d(:, k) = -K_stab * x_d(:, k);
    x_d(:, k+1) = A_sys * x_d(:, k) + B_sys * u_d(:, k);
end

% Plotting
t_axis = (0:steps) * T_s;

figure('Name', 'Problem 2d: Stabilization');
subplot(2,1,1);
plot(t_axis, x_d(1, :), 'LineWidth', 1.5); grid on;
ylabel('Glucose [g]'); title('Part (d): Stabilization with K_{stab}');
subplot(2,1,2);
plot(t_axis(1:end-1), u_d(1, :), 'r', 'LineWidth', 1); hold on;
plot(t_axis(1:end-1), u_d(2, :), 'b--', 'LineWidth', 1);
ylabel('Inputs'); xlabel('Time [h]'); legend('Insulin', 'Carbs');
grid on;

% 【自動保存】
saveas(gcf, 'Problem2_d_Stabilization.png');
fprintf('Graph saved: Problem2_d_Stabilization.png\n');