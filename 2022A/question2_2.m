% ---- MATLAB Code for Problem 2, Case (2) - GA ----
clear; clc; close all;

% 1. 定义物理参数 (与情况1相同)
params.rho = 1025; params.g = 9.8;
params.m = 2433; params.M = 4866;
params.k = 80000; params.R_f = 1;
params.omega = 2.2143; params.Ma = 1165.992;
params.cw = 167.8395; params.Fe = 4890;
params.kh = params.rho * params.g * (pi * params.R_f^2);

% 2. 遗传算法设置
nvars = 2; % 变量个数 [cg, p]
lb = [0, 0]; % 下界
ub = [100000, 1]; % 上界

% 定义适应度函数句柄
fitness_fcn = @(x) fitness_nonlinear_power(x, params);

% 设置GA选项
options = optimoptions('ga', ...
    'PopulationSize', 80, ...
    'MaxGenerations', 100, ...
    'EliteCount', 4, ... % 精英数量
    'SelectionFcn', @selectiontournament, ...
    'CrossoverFcn', @crossoverscattered, ...
    'MutationFcn', {@mutationgaussian, 1, 0.5}, ...
    'PlotFcn', {@gaplotbestf, @gaplotstopping}, ... % 可视化进程
    'Display', 'iter', ...
    'UseParallel', true); % 如果有Parallel Computing Toolbox，可以加速

% 3. 运行遗传算法
fprintf('--- 情况 (2): 非线性阻尼器 ---\n');
fprintf('遗传算法开始运行...\n');
[x_opt, neg_P_max] = ga(fitness_fcn, nvars, [], [], [], [], lb, ub, [], options);
P_max = -neg_P_max;

% 4. 输出结果
cg_opt = x_opt(1);
p_opt = x_opt(2);

fprintf('\n遗传算法运行结束。\n');
fprintf('最优阻尼系数 c_g_opt = %.4f\n', cg_opt);
fprintf('最优幂指数 p_opt = %.4f\n', p_opt);
fprintf('最大平均输出功率 P_max = %.2f W (%.3f kW)\n', P_max, P_max/1000);


function dydt = ode_system(t, y, cg, p, params)
    % 解构状态向量 y
    xm = y(1);
    vm = y(2);
    xM = y(3);
    vM = y(4);

    % 提取参数
    m = params.m; M = params.M; Ma = params.Ma;
    k = params.k; kh = params.kh; cw = params.cw;
    Fe = params.Fe; omega = params.omega;

    % 计算相对位移和速度
    x_rel = xm - xM;
    v_rel = vm - vM;

    % 计算各项力
    F_spring = k * x_rel;                       % 弹簧力
    F_pto_damping = cg * abs(v_rel)^p * v_rel;  % PTO非线性阻尼力
    F_hydro_restore = kh * xM;                  % 静水恢复力
    F_hydro_damping = cw * vM;                  % 兴波阻尼力
    F_excitation = Fe * cos(omega * t);         % 波浪激励力

    % 建立运动方程
    % 振子加速度
    dvm_dt = (-F_spring - F_pto_damping) / m;
    
    % 浮子加速度
    dvM_dt = (F_spring + F_pto_damping - F_hydro_restore - F_hydro_damping + F_excitation) / (M + Ma);
    
    % 构造导数向量
    dydt = [vm; dvm_dt; vM; dvM_dt];
end


function neg_P_avg = fitness_nonlinear_power(x, params)
    % x(1) = cg, x(2) = p
    cg = x(1);
    p = x(2);
    
    % 时域仿真设置
    T_period = 2 * pi / params.omega; % 波浪周期
    t_span = [0, 40 * T_period]; % 仿真40个周期
    y0 = [0; 0; 0; 0]; % 初始条件 [xm, vm, xM, vM]

    % 调用ode45求解
    ode_fcn = @(t, y) ode_system(t, y, cg, p, params);
    options = odeset('RelTol', 1e-5, 'AbsTol', 1e-7);
    [T, Y] = ode45(ode_fcn, t_span, y0, options);
    
    % 截取稳态部分 (后20个周期)
    steady_state_start_time = 20 * T_period;
    idx_steady = find(T >= steady_state_start_time);
    
    if isempty(idx_steady)
        neg_P_avg = 0; % 仿真失败，返回一个差的适应度
        return;
    end
    
    T_steady = T(idx_steady);
    Y_steady = Y(idx_steady, :);
    
    % 计算稳态下的平均功率
    vm_steady = Y_steady(:, 2);
    vM_steady = Y_steady(:, 4);
    v_rel = vm_steady - vM_steady;
    
    % 瞬时功率 P(t) = cg * |v_rel|^(p+2)
    P_inst = cg * abs(v_rel).^(p + 2);
    
    % 平均功率 (使用trapz进行梯形积分，更精确)
    P_avg = trapz(T_steady, P_inst) / (T_steady(end) - T_steady(1));
    
    % 返回负值，因为ga求最小值
    neg_P_avg = -P_avg;
end