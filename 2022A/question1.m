clear; clc; close all;

% =========================================================================
% 1. 定义系统参数
% =========================================================================
% 物理与系统参数
P.M = 4866;         % 浮子质量 (kg)
P.m = 2433;         % 震子质量 (kg)
P.k = 80000;        % 弹簧刚度 (N/m)
P.rho = 1025;       % 海水密度 (kg/m^3)
P.g = 9.8;          % 重力加速度 (m/s^2)
P.R_f = 1;          % 浮子底半径 (m)

% 波浪与水动力参数 (来自问题1)
P.omega = 1.4005;   % 波浪角频率 (rad/s)
P.Ma = 1335.535;    % 垂荡附加质量 (kg)
P.cw = 656.3616;    % 垂荡兴波阻尼系数 (N·s/m)
P.F_amp = 6250;     % 垂荡激励力振幅 (N)

% 派生参数
P.A = pi * P.R_f^2;             % 浮子水线面面积 (m^2)
P.kh = P.rho * P.g * P.A;       % 流体静力恢复系数 (N/m)

% 仿真参数
T_period = 2 * pi / P.omega;   % 一个波浪周期 (s)
T_sim = 40 * T_period;         % 总仿真时间 (s)
dt = 0.2;                      % 输出时间间隔 (s)
t_eval = 0:dt:T_sim;           % 求解器输出的时间点
S0 = [0; 0; 0; 0];              % 初始条件 [xm, vm, xM, vM]

fprintf('系统参数设置完毕。\n');
fprintf('波浪周期 T = %.4f s\n', T_period);
fprintf('总仿真时间 T_sim = %.4f s\n', T_sim);
fprintf('--------------------------------------------------\n');

% =========================================================================
% 2. 情况 (1): 线性阻尼模型
% =========================================================================
fprintf('开始求解 情况(1): 线性阻尼模型...\n');
P.cg = 10000; % 线性阻尼系数 (N·s/m)

% 使用 ode45 求解
options = odeset('RelTol', 1e-6, 'AbsTol', 1e-6); % 设置求解精度
[t1, S1] = ode45(@(t, S) odefun_linear(t, S, P), t_eval, S0, options);

% 提取结果
xm1 = S1(:,1); vm1 = S1(:,2);
xM1 = S1(:,3); vM1 = S1(:,4);

% 保存到 Excel
T_table1 = table(t1, xM1, vM1, xm1, vm1, 'VariableNames', {'Time_s', 'Floater_Displacement_m', 'Floater_Velocity_m_s', 'Oscillator_Displacement_m', 'Oscillator_Velocity_m_s'});
writetable(T_table1, 'result1-1.xlsx');
fprintf('结果已保存至 result1-1.xlsx\n');

% 输出指定时刻的结果
fprintf('线性模型在特定时刻的位移和速度:\n');
output_times = [10, 20, 40, 60, 100];
results_summary1 = interpolate_and_display(t1, S1, output_times);

fprintf('--------------------------------------------------\n');

% =========================================================================
% 3. 情况 (2): 非线性阻尼模型
% =========================================================================
fprintf('开始求解 情况(2): 非线性阻尼模型...\n');
P.cg_prime = 10000; % 非线性阻尼比例系数
P.p = 0.5;          % 幂指数

% 使用 ode45 求解
[t2, S2] = ode45(@(t, S) odefun_nonlinear(t, S, P), t_eval, S0, options);

% 提取结果
xm2 = S2(:,1); vm2 = S2(:,2);
xM2 = S2(:,3); vM2 = S2(:,4);

% 保存到 Excel
T_table2 = table(t2, xM2, vM2, xm2, vm2, 'VariableNames', {'Time_s', 'Floater_Displacement_m', 'Floater_Velocity_m_s', 'Oscillator_Displacement_m', 'Oscillator_Velocity_m_s'});
writetable(T_table2, 'result1-2.xlsx');
fprintf('结果已保存至 result1-2.xlsx\n');

% 输出指定时刻的结果
fprintf('非线性模型在特定时刻的位移和速度:\n');
results_summary2 = interpolate_and_display(t2, S2, output_times);

fprintf('--------------------------------------------------\n');

% =========================================================================
% 4. 可视化
% =========================================================================
fprintf('正在生成可视化图像...\n');

% 位移对比图
figure('Name', '位移对比', 'NumberTitle', 'off');
subplot(2,1,1);
plot(t1, xM1, 'b-', 'LineWidth', 1.5); hold on;
plot(t1, xm1, 'r--', 'LineWidth', 1.5);
grid on;
title('情况 (1): 线性阻尼 - 位移 vs. 时间');
xlabel('时间 (s)');
ylabel('位移 (m)');
legend('浮子位移 (x_M)', '震子位移 (x_m)');

subplot(2,1,2);
plot(t2, xM2, 'b-', 'LineWidth', 1.5); hold on;
plot(t2, xm2, 'r--', 'LineWidth', 1.5);
grid on;
title('情况 (2): 非线性阻尼 - 位移 vs. 时间');
xlabel('时间 (s)');
ylabel('位移 (m)');
legend('浮子位移 (x_M)', '震子位移 (x_m)');

% 速度对比图
figure('Name', '速度对比', 'NumberTitle', 'off');
subplot(2,1,1);
plot(t1, vM1, 'b-', 'LineWidth', 1.5); hold on;
plot(t1, vm1, 'r--', 'LineWidth', 1.5);
grid on;
title('情况 (1): 线性阻尼 - 速度 vs. 时间');
xlabel('时间 (s)');
ylabel('速度 (m/s)');
legend('浮子速度 (v_M)', '震子速度 (v_m)');

subplot(2,1,2);
plot(t2, vM2, 'b-', 'LineWidth', 1.5); hold on;
plot(t2, vm2, 'r--', 'LineWidth', 1.5);
grid on;
title('情况 (2): 非线性阻尼 - 速度 vs. 时间');
xlabel('时间 (s)');
ylabel('速度 (m/s)');
legend('浮子速度 (v_M)', '震子速度 (v_m)');

fprintf('程序运行完毕。\n');


% =========================================================================
% 辅助函数
% =========================================================================
% 线性模型的微分方程
function dSdt = odefun_linear(t, S, P)
    % S = [x_m, dot(x_m), x_M, dot(x_M)]
    % S = [S(1), S(2),    S(3), S(4)]
    
    % 相对位移和相对速度
    x_rel = S(1) - S(3);
    v_rel = S(2) - S(4);
    
    % 动态力
    F_spring = P.k * x_rel;
    F_damping_gen = P.cg * v_rel;
    F_exc = P.F_amp * cos(P.omega * t);
    
    % 震子 m 的加速度
    ddot_xm = (- F_spring - F_damping_gen) / P.m;
    
    % 浮子 M 的加速度
    ddot_xM = (F_spring + F_damping_gen - P.cw * S(4) - P.kh * S(3) + F_exc) / (P.M + P.Ma);
    
    % 状态向量的导数
    dSdt = [S(2); ddot_xm; S(4); ddot_xM];
end

% 非线性模型的微分方程
function dSdt = odefun_nonlinear(t, S, P)
    % S = [x_m, dot(x_m), x_M, dot(x_M)]
    % S = [S(1), S(2),    S(3), S(4)]

    % 相对位移和相对速度
    x_rel = S(1) - S(3);
    v_rel = S(2) - S(4);
    
    % 动态力 (注意非线性阻尼项)
    F_spring = P.k * x_rel;
    % F_dg = -c' * |v_rel|^p * sgn(v_rel)
    % 对震子的力为 F_dg，对浮子的力为 -F_dg
    F_damping_gen_on_m = -P.cg_prime * (abs(v_rel)^P.p) * sign(v_rel);
    F_exc = P.F_amp * cos(P.omega * t);
    
    % 震子 m 的加速度
    ddot_xm = (F_damping_gen_on_m - F_spring) / P.m;
    
    % 浮子 M 的加速度
    % F_dg' = -F_dg_on_m
    ddot_xM = (-F_damping_gen_on_m + F_spring - P.cw * S(4) - P.kh * S(3) + F_exc) / (P.M + P.Ma);

    % 状态向量的导数
    dSdt = [S(2); ddot_xm; S(4); ddot_xM];
end

% 用于插值和显示结果的函数
function results_table = interpolate_and_display(t, S, query_times)
    xm = S(:,1); vm = S(:,2);
    xM = S(:,3); vM = S(:,4);
    
    % 插值得到特定时刻的值
    xM_q = interp1(t, xM, query_times);
    vM_q = interp1(t, vM, query_times);
    xm_q = interp1(t, xm, query_times);
    vm_q = interp1(t, vm, query_times);
    
    % 创建结果表并显示
    results_table = table(query_times', xM_q', vM_q', xm_q', vm_q', ...
        'VariableNames', {'Time_s', 'Floater_Disp_m', 'Floater_Vel_ms', 'Oscillator_Disp_m', 'Oscillator_Vel_ms'});
    disp(results_table);
end