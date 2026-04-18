% MATLAB Code for Bench Dragon Simulation

clear;
clc;
close all;

%% 1. 定义常数和参数
N = 223; % 板凳总数
Num_Handles = N + 1; % 把手总数 (H_0 to H_223)

% 长度单位: cm
L = zeros(Num_Handles, 1);
L(1) = 341; % 龙头长度
L(2:N) = 220; % 龙身长度
L(N+1) = 220; % 龙尾长度

b = 55 / (2*pi); % 螺线参数 r = -b*theta
v0_cm = 100; % 龙头速度 (cm/s)

%% 2. 设置模拟时间和输出点
T_final = 300;
output_times = 0:60:T_final;
dt_velocity = 0.001; % 用于计算瞬时速度的微小时间步长

% 定义需要输出的把手索引
% 龙头(前): H_0 -> index 1
% 第1节龙身(前): H_1 -> index 2
% 第51节龙身(前): H_51 -> index 52
% 第101节龙身(前): H_101 -> index 102
% 第151节龙身(前): H_151 -> index 152
% 第201节龙身(前): H_201 -> index 202
% 龙尾(后): H_223 -> index 224
output_indices = [1, 2, 52, 102, 152, 202, 224];
output_labels = {'龙头 x(m)', '龙头 y(m)'; ...
                 '第 1 节龙身 x(m)', '第 1 节龙身 y(m)'; ...
                 '第 51 节龙身 x(m)', '第 51 节龙身 y(m)'; ...
                 '第 101 节龙身 x(m)', '第 101 节龙身 y(m)'; ...
                 '第 151 节龙身 x(m)', '第 151 节龙身 y(m)'; ...
                 '第 201 节龙身 x(m)', '第 201 节龙身 y(m)'; ...
                 '龙尾（后） x(m)', '龙尾（后） y(m)'};
velocity_labels = {'龙头 (m/s)'; '第 1 节龙身 (m/s)'; '第 51 节龙身 (m/s)'; ...
                   '第 101 节龙身 (m/s)'; '第 151 节龙身 (m/s)'; ...
                   '第 201 节龙身 (m/s)'; '龙尾（后） (m/s)'};

% 初始化结果存储矩阵
pos_results_x = zeros(length(output_indices), length(output_times));
pos_results_y = zeros(length(output_indices), length(output_times));
vel_results = zeros(length(output_indices), length(output_times));

%% 3. 初始化 (t=0)
theta = zeros(Num_Handles, 1);
% 初始时，龙头位于第16圈，我们设定其在x轴正半轴上
theta(1) = -16 * 2 * pi;

% 使用 fzero 递推计算整个龙身的初始角度
fzero_options = optimset('Display','off');
for i = 2:Num_Handles
    theta_prev = theta(i-1);
    L_i = L(i-1); % 注意L的索引，L(i-1)是H_{i-2}和H_{i-1}之间的距离
    
    % 定义约束方程
    constraint_eq = @(theta_curr) b^2*theta_curr^2 + b^2*theta_prev^2 - ...
        2*b^2*theta_curr*theta_prev*cos(theta_curr - theta_prev) - L_i^2;
    
    % 初始猜测值 (基于弧长近似)
    guess = theta_prev + L_i / (b * abs(theta_prev));
    theta(i) = fzero(constraint_eq, guess, fzero_options);
end

%% 4. 主循环
output_counter = 1;
for t = 0:T_final
    
    % --- 检查是否为输出时刻 ---
    if ismember(t, output_times)
        % a) 计算当前时刻的位置 (cm)
        r = -b * theta;
        x = r .* cos(theta);
        y = r .* sin(theta);
        
        % b) 计算当前时刻的速度 (cm/s)
        % 使用微小时间步长 dt_velocity 进行前向差分
        dtheta0_dt = v0_cm / (b * sqrt(1 + theta(1)^2));
        theta_next_dt = zeros(Num_Handles, 1);
        theta_next_dt(1) = theta(1) + dtheta0_dt * dt_velocity;
        
        % 计算微小步长后的整个龙的位置
        for i = 2:Num_Handles
            theta_prev_dt = theta_next_dt(i-1);
            L_i = L(i-1);
            constraint_eq_dt = @(theta_curr) b^2*theta_curr^2 + b^2*theta_prev_dt^2 - ...
                2*b^2*theta_curr*theta_prev_dt*cos(theta_curr - theta_prev_dt) - L_i^2;
            guess_dt = theta_prev_dt + L_i / (b * abs(theta_prev_dt));
            theta_next_dt(i) = fzero(constraint_eq_dt, guess_dt, fzero_options);
        end
        
        r_next_dt = -b * theta_next_dt;
        x_next_dt = r_next_dt .* cos(theta_next_dt);
        y_next_dt = r_next_dt .* sin(theta_next_dt);
        
        % 计算速度分量
        vx = (x_next_dt - x) / dt_velocity;
        vy = (y_next_dt - y) / dt_velocity;
        
        % 计算速率 (speed)
        v = sqrt(vx.^2 + vy.^2);
        
        % c) 存储特定把手的结果 (单位转换为 m 和 m/s)
        pos_results_x(:, output_counter) = x(output_indices) / 100;
        pos_results_y(:, output_counter) = y(output_indices) / 100;
        vel_results(:, output_counter) = v(output_indices) / 100;
        
        output_counter = output_counter + 1;
    end
    
    % --- 更新状态到下一秒 ---
    if t < T_final
        % 计算当前龙头角速度
        dtheta0_dt_sec = v0_cm / (b * sqrt(1 + theta(1)^2));
        % 更新龙头角度到 t+1 秒
        theta(1) = theta(1) + dtheta0_dt_sec * 1.0; % 时间步长为1s
        
        % 基于新的龙头位置，重新计算整个龙身的位置
        for i = 2:Num_Handles
            theta_prev = theta(i-1);
            L_i = L(i-1);
            constraint_eq = @(theta_curr) b^2*theta_curr^2 + b^2*theta_prev^2 - ...
                2*b^2*theta_curr*theta_prev*cos(theta_curr - theta_prev) - L_i^2;
            guess = theta_prev + L_i / (b * abs(theta_prev));
            theta(i) = fzero(constraint_eq, guess, fzero_options);
        end
    end
end

%% 5. 格式化输出结果
fprintf('表 1 论文中位置结果的格式\n');
fprintf('%-20s', '');
for t = output_times
    fprintf('%15s', sprintf('%d s', t));
end
fprintf('\n');
for i = 1:length(output_indices)
    fprintf('%-20s', output_labels{i, 1});
    for j = 1:length(output_times)
        fprintf('%15.6f', pos_results_x(i, j));
    end
    fprintf('\n');
    fprintf('%-20s', output_labels{i, 2});
    for j = 1:length(output_times)
        fprintf('%15.6f', pos_results_y(i, j));
    end
    fprintf('\n');
end

fprintf('\n表 2 论文中速度结果的格式\n');
fprintf('%-20s', '');
for t = output_times
    fprintf('%15s', sprintf('%d s', t));
end
fprintf('\n');
for i = 1:length(output_indices)
    fprintf('%-20s', velocity_labels{i});
    for j = 1:length(output_times)
        fprintf('%15.6f', vel_results(i, j));
    end
    fprintf('\n');
end