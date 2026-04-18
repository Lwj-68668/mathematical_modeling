%% plot_final_configuration_Q2.m
%
% 描述:
%   本脚本用于可视化“板凳龙”在第二问（修正版）中确定的终止时刻的最终形态。
%   根据 `bench_dragon_result2.m` 的计算，终止事件为“非相邻板凳面积重叠”。
%   脚本会计算并绘制此刻所有板凳和把手的位置，并高亮显示发生碰撞的板凳对。
%
% 作者: ChatGPT (根据新答案修改)
% 日期: 2023-10-27

clear; clc; close all;

%% ------------------ 1. 常量与参数 (SI 单位: m, s, rad) ------------------
fprintf('设置物理参数...\n');
p  = 0.55;              % 螺距 (m)
b  = p/(2*pi);          % r = b*theta (m/rad)
N_board   = 223;        % 板凳总数
N_handle  = N_board + 1;% 把手中心个数
w  = 0.30;              % 板凳宽度 (m)
e  = 0.275;             % 孔中心距各自最近板头的距离 (m)
L1 = 3.41;              % 龙头板长 (m)
Lx = 2.20;              % 龙身/尾板长 (m)
d  = zeros(N_board,1);  % 同板两孔中心距（刚性约束）
d(1)           = L1 - 2*e;      % = 2.86 m
d(2:N_board)   = Lx - 2*e;      % = 1.65 m

%% ------------------ 2. 计算终止时刻的位形 ------------------
% 根据 bench_dragon_result2.m 的输出设置终止状态
theta1_star = 26.146534759; % 终止时的龙头角度 (rad)
t_star      = 412.473838;  % 终止时间 (s)
colliding_pair = [1, 9];   % 发生碰撞的板凳编号

fprintf('计算终止时刻 (theta1 = %.4f rad) 的龙身位形...\n', theta1_star);

% 计算全链的角度
thetas_final = calculate_chain_thetas(theta1_star, d, b, N_handle);

% 计算所有把手的直角坐标
x_handles = b * thetas_final .* cos(thetas_final);
y_handles = b * thetas_final .* sin(thetas_final);

fprintf('位形计算完成。\n');

%% ------------------ 3. 绘制最终形态 ------------------
fprintf('开始绘图...\n');
figure('Name', '板凳龙终止形态 (Q2)', 'Position', [100, 100, 900, 900]);
hold on;
grid on;
box on;
axis equal;

% --- a. 绘制参考螺线轨迹 ---
theta_max_vis = max(thetas_final) + pi; % 稍微多画一点
theta_spiral = linspace(0, theta_max_vis, 2000);
x_spiral = b * theta_spiral .* cos(theta_spiral);
y_spiral = b * theta_spiral .* sin(theta_spiral);
plot(x_spiral, y_spiral, 'k--', 'LineWidth', 1.0, 'DisplayName', '阿基米德螺线');

% --- b. 绘制每一节板凳 (矩形) ---
for i = 1:N_board
    % 获取当前板凳连接的两个把手的位置
    p1 = [x_handles(i); y_handles(i)];
    p2 = [x_handles(i+1); y_handles(i+1)];
    
    % 计算板凳的几何参数
    u = (p2 - p1) / norm(p2 - p1); % 主轴方向向量 (从p1指向p2)
    n = [-u(2); u(1)];             % 法向向量
    
    % 计算板凳的四个角点
    front_end = p1 - e * u;
    rear_end  = p2 + e * u;
    
    v1 = front_end + (w/2) * n; % 前-右 角点
    v2 = front_end - (w/2) * n; % 前-左 角点
    v3 = rear_end  - (w/2) * n; % 后-左 角点
    v4 = rear_end  + (w/2) * n; % 后-右 角点
    
    corners_x = [v1(1), v2(1), v3(1), v4(1)];
    corners_y = [v1(2), v2(2), v3(2), v4(2)];
    
    % 根据类型选择颜色和样式
    if i == 1
        face_color = [1, 0.4, 0.4]; % 红色 - 龙头
    elseif i == N_board
        face_color = [0.4, 0.6, 1]; % 蓝色 - 龙尾
    else
        face_color = [0.8, 0.8, 0.8]; % 灰色 - 龙身
    end
    
    % 高亮碰撞的板凳
    if ismember(i, colliding_pair)
        edge_color = 'm'; % 洋红色
        line_width = 2.0;
        face_alpha = 1.0; % 不透明
    else
        edge_color = 'k'; % 黑色
        line_width = 0.5;
        face_alpha = 0.8; % 半透明
    end
    
    patch(corners_x, corners_y, face_color, 'FaceAlpha', face_alpha, ...
          'EdgeColor', edge_color, 'LineWidth', line_width);
end

% --- c. 绘制把手中心 ---
plot(x_handles, y_handles, 'o', 'MarkerSize', 4, ...
    'MarkerFaceColor', 'y', 'MarkerEdgeColor', 'k', 'DisplayName', '把手中心');

% --- d. 美化图像 ---
title_str = sprintf('“板凳龙”终止形态 (板凳 %d 与 %d 发生碰撞)\nt* = %.3f s, \\theta_1* = %.3f rad', ...
                    colliding_pair(1), colliding_pair(2), t_star, theta1_star);
title(title_str, 'FontSize', 16);
xlabel('x 坐标 (m)', 'FontSize', 12);
ylabel('y 坐标 (m)', 'FontSize', 12);

% 自动缩放视图到核心区域
margin = 5; % 边界余量 (m)
xlim([min(x_handles) - margin, max(x_handles) + margin]);
ylim([min(y_handles) - margin, max(y_handles) + margin]);

% 创建自定义图例
h_head = patch(NaN, NaN, [1, 0.4, 0.4]);
h_body = patch(NaN, NaN, [0.8, 0.8, 0.8]);
h_tail = patch(NaN, NaN, [0.4, 0.6, 1]);
h_colliding = patch(NaN, NaN, 'w', 'EdgeColor', 'm', 'LineWidth', 2.0); % 仅用于图例
h_handles = findobj(gca, 'Type', 'line', 'DisplayName', '把手中心');
h_spiral = findobj(gca, 'Type', 'line', 'DisplayName', '阿基米德螺线');
legend([h_head, h_body, h_tail, h_colliding, h_handles, h_spiral], ...
       '龙头 (第1节)', '龙身 (第2-222节)', '龙尾 (第223节)', ...
       sprintf('碰撞板凳 (%d & %d)', colliding_pair(1), colliding_pair(2)), ...
       '把手中心', '螺线轨迹', ...
       'Location', 'northwest', 'FontSize', 10);

hold off;
fprintf('绘图完成。\n');


%% ============================ 辅助函数 ============================

function thetas = calculate_chain_thetas(theta1, d, b, N_handle)
    % 从给定的龙头角度theta1开始，计算整个龙链的角度
    thetas = zeros(N_handle, 1);
    thetas(1) = theta1;
    
    for i = 1:(N_handle-1)
        di = d(i);
        th_prev = thetas(i);
        
        % 为牛顿法提供一个好的初值（小圆弧近似）
        if abs(th_prev) < 1e-9 % 几乎不可能在终止时发生，但保留稳健性
            phi0 = di / b;
        else
            phi0 = th_prev + di / (b * th_prev);
        end
        
        thetas(i+1) = solve_next_theta(th_prev, di, phi0, b);
    end
end

function phi = solve_next_theta(theta_prev, di, phi0, b)
    % 牛顿迭代法求解下一个把手的角度 phi
    % 解方程: ||r(phi) - r(theta_prev)||^2 - di^2 = 0
    
    phi = phi0; % 初始猜测
    
    for it = 1:20 % 通常几次迭代就足够收敛
        dlt = theta_prev - phi;
        F = b^2 * (theta_prev^2 + phi^2 - 2*theta_prev*phi*cos(dlt)) - di^2;
        
        if abs(F) < 1e-12, break; end
        
        dF_dphi = 2*b^2 * (phi - theta_prev*cos(dlt) - theta_prev*phi*sin(dlt));
        
        % 防止除以零
        if abs(dF_dphi) < 1e-12, break; end
        
        step = -F / dF_dphi;
        phi = phi + step;
    end
end