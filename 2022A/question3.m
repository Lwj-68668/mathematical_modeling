%% 波浪能装置耦合动力学仿真 - 问题三
% -------------------------------------------------------------------------
% 描述: 
%   本脚本用于求解问题三的四自由度(4-DOF)耦合动力学模型。
%   自由度: 浮子垂荡(Heave), 浮子纵摇(Pitch), 
%            振子相对滑动(Slide), 中轴绝对转动(Rotation)。
%
% 模型假设与补充条件:
% 1. 浮子转动惯量(I_M): 假设浮子总质量在其表面积上均匀分布，
%    据此计算了圆柱和圆锥部分的质量，并用平行轴定理求得总转动惯量。
% 2. 垂荡静水恢复系数(k_h): 根据 k_h = rho * g * A_w 计算。
% 3. 振子平衡位置(R_eq): 根据静态力平衡 mg = k * dL 计算。
% 4. 旋转中心: 假设浮子纵摇运动围绕其质心进行。
% -------------------------------------------------------------------------

clear; clc; close all;

%% 1. 定义系统参数
% 将所有参数存储在结构体 `params` 中，方便传递
params = struct();

% -- 给定物理常数
params.rho = 1025;      % 海水密度 (kg/m^3)
params.g = 9.8;         % 重力加速度 (m/s^2)

% -- 浮子几何与质量参数
params.m_float = 4866;  % 浮子总质量 (kg)
params.R_base = 1;      % 浮子底半径 (m)
params.h_cyl = 3;       % 浮子圆柱部分高度 (m)
params.h_cone = 0.8;    % 浮子圆锥部分高度 (m)

% -- 振子与PTO系统参数
params.m_osc = 2433;    % 振子质量 (kg)
params.k_spring = 80000;% 弹簧刚度 (N/m)
params.L0_spring = 0.5; % 弹簧原长 (m)
params.k_torsion = 250000; % 扭转弹簧刚度 (N·m)
params.c_g1 = 10000;    % 直线阻尼器系数 (N·s/m)
params.c_g2 = 1000;     % 旋转阻尼器系数 (N·m·s)

% -- 问题三特定的水动力参数
params.omega = 1.7152;          % 入射波浪频率 (rad/s)
params.M_a = 1028.876;          % 垂荡附加质量 (kg)
params.J_M = 7001.914;          % 纵摇附加转动惯量 (kg·m^2)
params.c_w = 683.4558;          % 垂荡兴波阻尼系数 (N·s/m)
params.c_w_theta = 654.3383;    % 纵摇兴波阻尼系数 (N·m·s)
params.F_amp = 3640;            % 垂荡激励力振幅 (N)
params.L_amp = 1690;            % 纵摇激励力矩振幅 (N·m)
params.K_theta = 8890.7;        % 静水恢复力矩系数 (N·m) - 给定

%% 2. 计算补充参数 (基于上述假设)

% -- 2.1. 计算垂荡静水恢复系数 k_h
A_w = pi * params.R_base^2;
params.k_h = params.rho * params.g * A_w;

% -- 2.2. 计算振子平衡位置 R_eq
dL_static = (params.m_osc * params.g) / params.k_spring;
params.R_eq = params.L0_spring + dL_static;

% -- 2.3. 计算浮子绕其质心的转动惯量 I_M (复杂计算)
% 表面积计算
L_cone_slant = sqrt(params.R_base^2 + params.h_cone^2);
A_cone_surf = pi * params.R_base * L_cone_slant;
A_cyl_surf = 2 * pi * params.R_base * params.h_cyl;
A_total = A_cone_surf + A_cyl_surf;

% 表面质量密度
sigma = params.m_float / A_total;

% 各部分质量
m_cone = sigma * A_cone_surf;
m_cyl = sigma * A_cyl_surf;

% 各部分质心位置 (以圆锥顶点为原点, z轴向上)
z_cone_com = params.h_cone * 2/3;
z_cyl_com = params.h_cone + params.h_cyl / 2;

% 总质心位置
z_total_com = (m_cone * z_cone_com + m_cyl * z_cyl_com) / params.m_float;

% 各部分绕自身质心的转动惯量 (I_xx 或 I_yy)
% 空心圆锥壳(绕过质心且垂直于对称轴的轴)
I_cone_com = m_cone * (params.R_base^2/4 + params.h_cone^2/18);
% 空心圆柱壳(绕过质心且垂直于对称轴的轴)
I_cyl_com = m_cyl * (params.R_base^2/2 + params.h_cyl^2/12);

% 使用平行轴定理
d_cone = z_total_com - z_cone_com;
d_cyl = z_cyl_com - z_total_com;
I_M_total = (I_cone_com + m_cone*d_cone^2) + (I_cyl_com + m_cyl*d_cyl^2);
params.I_M = I_M_total;


%% 3. 仿真设置与求解
% -- 时间设置
T_period = 2*pi / params.omega;
t_end = 40 * T_period;
dt = 0.2;
t_eval = 0:dt:t_end;

% -- 初始条件: [x_M, dx_M, theta_M, dtheta_M, x_r, dx_r, theta_S, dtheta_S]
S0 = zeros(8, 1); % 从静止状态开始

% -- ODE求解器设置
options = odeset('RelTol', 1e-6, 'AbsTol', 1e-6);

% -- 调用ODE求解器
[t_out, S_out] = ode45(@(t, S) odefun_problem3(t, S, params), t_eval, S0, options);

%% 4. 结果后处理与输出
% -- 提取各个状态变量
x_M = S_out(:, 1);      % 浮子垂荡位移
dx_M = S_out(:, 2);     % 浮子垂荡速度
theta_M = S_out(:, 3);  % 浮子纵摇角位移
dtheta_M = S_out(:, 4); % 浮子纵摇角速度
x_r = S_out(:, 5);      % 振子相对位移
dx_r = S_out(:, 6);     % 振子相对速度
theta_S = S_out(:, 7);  % 中轴绝对角位移
dtheta_S = S_out(:, 8); % 中轴绝对角速度

% -- 振子绝对运动状态 (用于理解，非题目要求)
% 振子的绝对垂向位移：z_osc = x_M - (R_eq + x_r)*cos(theta_S)
% 振子的绝对角位移: theta_S
z_osc_abs = x_M - (params.R_eq + x_r) .* cos(theta_S);

% -- 在命令窗口打印指定时刻的结果
fprintf('-------------------------------------------------------------------------------------------------\n');
fprintf('问题三: 仿真结果\n');
fprintf('-------------------------------------------------------------------------------------------------\n');
fprintf('%-5s | %-15s | %-15s | %-15s | %-15s | %-15s \n', ...
        'Time', 'Float Heave(m)', 'Float Vel(m/s)', 'Float Pitch(rad)', ...
        'Float pVel(rad/s)', 'Oscillator Angle(rad)');
fprintf('-------------------------------------------------------------------------------------------------\n');
time_points = [10, 20, 40, 60, 100];
for t_point = time_points
    % 使用插值确保能取到精确时间点的值
    x_M_p = interp1(t_out, x_M, t_point);
    dx_M_p = interp1(t_out, dx_M, t_point);
    theta_M_p = interp1(t_out, theta_M, t_point);
    dtheta_M_p = interp1(t_out, dtheta_M, t_point);
    theta_S_p = interp1(t_out, theta_S, t_point); % 振子角位移即中轴角位移
    
    fprintf('%-5.1f | %-15.4f | %-15.4f | %-15.4f | %-15.4f | %-15.4f \n', ...
            t_point, x_M_p, dx_M_p, theta_M_p, dtheta_M_p, theta_S_p);
end
fprintf('-------------------------------------------------------------------------------------------------\n');


% -- 将完整结果存入Excel文件
results_table = table(t_out, x_M, dx_M, theta_M, dtheta_M, x_r, dx_r, theta_S, dtheta_S);
results_table.Properties.VariableNames = {
    'Time_s', ...
    'Float_Heave_Displacement_m', 'Float_Heave_Velocity_mps', ...
    'Float_Pitch_Displacement_rad', 'Float_Pitch_Velocity_radps', ...
    'Oscillator_Relative_Displacement_m', 'Oscillator_Relative_Velocity_mps', ...
    'Oscillator_Absolute_Angle_rad', 'Oscillator_Absolute_Angular_Velocity_radps'
    };

writetable(results_table, 'result3.xlsx');
disp('仿真完成，完整结果已保存到 result3.xlsx 文件中。');


function dSdt = odefun_problem3(t, S, params)
% -------------------------------------------------------------------------
% 状态向量 S 的导数计算函数
% S = [x_M, dx_M, theta_M, dtheta_M, x_r, dx_r, theta_S, dtheta_S]
%     S(1) S(2)  S(3)    S(4)      S(5) S(6)   S(7)    S(8)
% -------------------------------------------------------------------------

%% 1. 解包状态变量和参数
% -- 状态变量
x_M      = S(1);
dx_M     = S(2);
theta_M  = S(3);
dtheta_M = S(4);
x_r      = S(5);
dx_r     = S(6);
theta_S  = S(7);
dtheta_S = S(8);

% -- 参数 (为方便使用，解包部分关键参数)
m_float    = params.m_float;
m_osc      = params.m_osc;
I_M        = params.I_M;
M_a        = params.M_a;
J_M        = params.J_M;
c_w        = params.c_w;
c_w_theta  = params.c_w_theta;
k_h        = params.k_h;
K_theta    = params.K_theta;
k_spring   = params.k_spring;
k_torsion  = params.k_torsion;
c_g1       = params.c_g1;
c_g2       = params.c_g2;
R_eq       = params.R_eq;
g          = params.g;
omega      = params.omega;
F_amp      = params.F_amp;
L_amp      = params.L_amp;

%% 2. 计算外部激励
F_wave = F_amp * cos(omega * t);
L_wave = L_amp * cos(omega * t);

%% 3. 计算各个自由度的加速度

% -- 3.1 计算浮子纵摇角加速度 (dd_theta_M)
% (I_M + J_M) * dd_theta_M = L_wave - c_w_theta*dtheta_M - K_theta*theta_M 
%                           + k_torsion*(theta_S - theta_M) + c_g2*(dtheta_S - dtheta_M)
dd_theta_M = (L_wave - c_w_theta*dtheta_M - K_theta*theta_M + k_torsion*(theta_S - theta_M) + c_g2*(dtheta_S - dtheta_M)) ...
             / (I_M + J_M);

% -- 3.2 计算中轴绝对转动角加速度 (dd_theta_S)
% m(R_eq+x_r)^2 * dd_theta_S = -k_t(th_S-th_M) - c_g2(dth_S-dth_M) - mg(R_eq+x_r)sin(th_S) - 2m(R_eq+x_r)dx_r*dth_S
numerator_dd_theta_S = -k_torsion*(theta_S - theta_M) - c_g2*(dtheta_S - dtheta_M) ...
                       - m_osc*g*(R_eq + x_r)*sin(theta_S) - 2*m_osc*(R_eq + x_r)*dx_r*dtheta_S;
denominator_dd_theta_S = m_osc * (R_eq + x_r)^2;
% 增加数值稳定性，防止分母为零
dd_theta_S = numerator_dd_theta_S / (denominator_dd_theta_S + eps);

% -- 3.3 计算垂荡和滑动耦合加速度 (dd_x_M, dd_x_r)
% 求解线性方程组: A * [dd_x_M; dd_x_r] = B

% 构造质量-惯性矩阵 A
A = [m_float + M_a + m_osc,   -m_osc * cos(theta_S);
     -m_osc * cos(theta_S),    m_osc];

% 构造广义力向量 B
B1 = F_wave - c_w*dx_M - k_h*x_M ...
     + m_osc*(R_eq + x_r)*dtheta_S^2*cos(theta_S) ...
     - 2*m_osc*dx_r*dtheta_S*sin(theta_S) ...
     + m_osc*(R_eq + x_r)*dd_theta_S*sin(theta_S);

B2 = m_osc*(R_eq + x_r)*dtheta_S^2 - k_spring*x_r - c_g1*dx_r - m_osc*g*cos(theta_S);

B = [B1; B2];

% 求解加速度向量
accel_vector = A \ B;
dd_x_M = accel_vector(1);
dd_x_r = accel_vector(2);


%% 4. 组装状态向量的导数 dSdt
dSdt = zeros(8, 1);
dSdt(1) = dx_M;
dSdt(2) = dd_x_M;
dSdt(3) = dtheta_M;
dSdt(4) = dd_theta_M;
dSdt(5) = dx_r;
dSdt(6) = dd_x_r;
dSdt(7) = dtheta_S;
dSdt(8) = dd_theta_S;

end