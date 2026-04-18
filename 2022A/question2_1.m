% MATLAB 脚本的中文翻译

% --- 1. 定义系统参数 ---
% 固定参数
M = 4866.0;      % 浮子质量 (kg)
m = 2433.0;      % 振子质量 (kg)
k = 80000.0;     % 弹簧刚度 (N/m)
r_floater = 1.0; % 浮子底部半径 (m)
rho = 1025.0;    % 海水密度 (kg/m^3)
g = 9.8;         % 重力加速度 (m/s^2)

% 问题2专用参数 (虽然此处只计算情况1，但这些参数定义不变)
omega = 2.2143;  % 波浪频率 (rad/s)
Ma = 1165.992;   % 附加质量 (kg)
cw = 167.8395;   % 辐射阻尼 (N·s/m)
Fe = 4890.0;     % 激励力幅值 (N)

% 计算导出参数
kh = rho * g * pi * r_floater^2; % 静水刚度
F0 = [0; Fe]; % 复激励力向量 (列向量)

% 构建不含阻尼部分的矩阵
M_mat = [m, 0; 0, M + Ma];
K_mat = [k, -k; -k, k + kh];

% --- 4. 执行求解器 ---
% 调用主求解函数。这些函数将调用局部辅助函数。
solve_case1(omega, M_mat, K_mat, cw, F0);


% --- 局部函数（定义在脚本末尾） ---

% --- 2. 求解情况 (1)：恒定阻尼 c_g ---
function power = calculate_power_case1(cg, omega, M_mat, K_mat, cw, F0)
    % 计算给定恒定阻尼 cg 的平均功率
    
    % 构建阻尼矩阵 C
    C_mat = [cg, -cg; -cg, cg + cw];
    
    % 构建动态刚度矩阵 Z(jω)
    Z_mat = -omega^2 * M_mat + 1i * omega * C_mat + K_mat;
    
    % 求解复振幅 X = Z^{-1} * F0
    try
        X = Z_mat \ F0; % MATLAB的反斜杠运算符用于求解线性系统
    catch ME
        % 捕获奇异矩阵错误，返回0功率
        if (strcmp(ME.identifier,'MATLAB:singularMatrix'))
            power = 0; 
            return;
        else
            rethrow(ME); % 重新抛出其他错误
        end
    end
        
    Xm = X(1); % MATLAB 中的索引是基于1的
    XM = X(2);
    
    % 计算平均功率 P_avg = 0.5 * cg * omega^2 * |Xm - XM|^2
    power = 0.5 * cg * omega^2 * abs(Xm - XM)^2;
end

function solve_case1(omega, M_mat, K_mat, cw, F0)
    fprintf("--- 求解情况 (1)：恒定阻尼系数 ---\n");
    
    % 在指定区间进行网格搜索
    cg_values = linspace(0, 100000, 2001);
    power_values = zeros(size(cg_values)); % 预分配以提高效率
    
    for i = 1:length(cg_values)
        power_values(i) = calculate_power_case1(cg_values(i), omega, M_mat, K_mat, cw, F0);
    end
    
    % 寻找最大功率和最优阻尼
    [max_power, max_power_idx] = max(power_values);
    optimal_cg = cg_values(max_power_idx);
    
    fprintf("计算完成！\n");
    fprintf("最优阻尼系数 c_g_opt = %.4f N·s/m\n", optimal_cg);
    fprintf("最大平均输出功率 P_max = %.4f kW\n", max_power / 1000);
    
    % 绘图
    figure('Name', '情况 1：恒定阻尼'); % 创建一个新的图形窗口
    plot(cg_values, power_values / 1000, 'b-', 'DisplayName', '平均功率');
    hold on; % 保持当前绘图并添加新绘图
    scatter(optimal_cg, max_power / 1000, 100, 'r', 'o', 'filled', ...
            'DisplayName', sprintf('最优工作点 (%.4f, %.4f kW)', optimal_cg, max_power/1000));
    hold off; % 释放保持
    title('情况 1：平均功率 vs. 恒定阻尼系数');
    xlabel('阻尼系数 $c_g$ (N·s/m)', 'Interpreter', 'latex'); % 使用 LaTeX 显示符号
    ylabel('平均功率 (kW)');
    grid on;
    legend('Location', 'best'); % 自动寻找图例的最佳位置
    box on; % 在绘图区域添加边框
end