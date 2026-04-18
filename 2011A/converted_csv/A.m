% =========================================================================
% 2011年数学建模国赛A题 - A区复合污染源定位分析 (修正版V4 - 优化近源点扩散)
%
% 核心方法:
% 1. 假设污染来自区域内所有已知源的叠加。
% 2. 源位置固定, 优化变量为各源的强度(Q)和主导风向(Angle)。
% 3. 建立 多点源(高斯烟羽) + 多线源(经验衰减) 的复合传播模型。
% 4. 优化算法: 粒子群算法 (particleswarm)。
% 5. 目标函数: 最小化模型预测值与真实观测值的平方和误差(SSE)。
%
% 修正说明:
%   - 修正了绘制风向箭头的变量名错误 (已在V3中修正)。
%   - 提高了工业源强度的上限 (已在V3中提高)。
%   - **关键修正:** 在 calculate_concentration_revised 函数中，
%     对于采样点与工业点源距离极近的情况，使用简单的反距离衰减模型，
%     而非高斯模型，以避免高斯模型在源点处存在的数值奇点问题，
%     并允许优化器为高污染点（如ID 6）分配合理的源强度。
%   - 增加了particleswarm的SwarmSize和MaxIterations，提高优化效果。
%
% 作者: AI 模型
% 日期: 2023-10-27
% 修正: 2023-10-27 (近源点扩散处理策略优化)
% =========================================================================

clear; clc; close all;

%% 1. 数据加载与预处理
opts1 = detectImportOptions('attachment1.csv');
opts1.VariableNames = {'ID', 'x', 'y', 'Altitude', 'FuncArea'};
data1 = readtable('attachment1.csv', opts1);
opts2 = detectImportOptions('attachment2.csv');
opts2.VariableNames = {'ID', 'As', 'Cd', 'Cr', 'Cu', 'Hg', 'Ni', 'Pb', 'Zn'};
data2 = readtable('attachment2.csv', opts2);
data_full = outerjoin(data1, data2, 'Keys', 'ID', 'MergeKeys', true);
disp('数据加载与合并完成。');

%% 2. 定义和筛选A区数据
x_range_A = [0, 5000];
y_range_A = [1500, 4500];
is_in_A = data_full.x >= x_range_A(1) & data_full.x <= x_range_A(2) & ...
            data_full.y >= y_range_A(1) & data_full.y <= y_range_A(2);
data_A = data_full(is_in_A, :);

% --- 新模型的核心：定义已知的源 ---
% 工业点源 (FuncArea 2)
% 筛选A区内的功能区为2（工业区）的采样点作为潜在工业点源
industrial_sources = data_A(data_A.FuncArea == 2, {'x', 'y', 'ID'}); % 额外保存ID便于溯源
n_ind_sources = height(industrial_sources);

% 交通线源 (FuncArea 4)
% 筛选A区内的功能区为4（主干道路区）的采样点，并按X坐标排序以构成线段
road_points_A = data_A(data_A.FuncArea == 4, :);
road_points_A = sortrows(road_points_A, 'x'); 
road_segments = cell(height(road_points_A)-1, 1);
for i = 1:height(road_points_A)-1
    road_segments{i} = [road_points_A.x(i), road_points_A.y(i); ...
                        road_points_A.x(i+1), road_points_A.y(i+1)];
end

% 观测数据 (目标污染物为Pb)
obs_points = [data_A.x, data_A.y];
obs_Pb_conc = data_A.Pb;

fprintf('已定义A区，共包含 %d 个采样点。\n', height(data_A));
fprintf('模型包含 %d 个固定工业点源 和 %d 段交通线源。\n', ...
    n_ind_sources, length(road_segments));
fprintf('工业点源位置及其ID:\n');
for i = 1:n_ind_sources
    fprintf('  源 %d (ID %d): (%.1f, %.1f)\n', i, industrial_sources.ID(i), industrial_sources.x(i), industrial_sources.y(i));
end

%% 3. 定义修正后的传播模型和目标函数
% 优化变量: params = [Q_ind_1, Q_ind_2, ..., Q_traffic, wind_angle]
% wind_angle: 0-360度, 0=东风, 90=北风, 180=西风, 270=南风 (风吹向的方向)
objectiveFunction = @(params) calculate_sse_revised(params, obs_points, obs_Pb_conc, industrial_sources, road_segments);

disp('修正版(V4)传播模型和目标函数定义完成。');

%% 4. 优化求解
n_vars = n_ind_sources + 1 + 1; % 工业源数量 + 1个交通源强 + 1个风向

% --- 约束条件 (搜索边界) ---
% 工业源强 (μg/s)
lb_Q_ind = zeros(1, n_ind_sources);
ub_Q_ind = repmat(5e9, 1, n_ind_sources); % *** 再次大幅提高工业源强上限 (到5e9) ***

% 交通线源强度 (μg/(m*s))
lb_Q_traffic = 0;
ub_Q_traffic = 1e6;

% 风向角度 (度)
lb_wind_angle = 0;
ub_wind_angle = 360;

lb = [lb_Q_ind, lb_Q_traffic, lb_wind_angle];
ub = [ub_Q_ind, ub_Q_traffic, ub_wind_angle];

% --- 使用粒子群算法进行全局优化 ---
% 增加粒子数和迭代次数，提高找到全局最优的可能性
options = optimoptions('particleswarm', 'Display', 'iter', 'HybridFcn', @fmincon, ...
                       'SwarmSize', 500, 'MaxIterations', 3000, 'FunctionTolerance', 1e-6); 
disp('开始使用粒子群算法进行优化(V4)...');
rng default; % 设置随机数种子，使结果可复现
[best_params, min_sse] = particleswarm(objectiveFunction, n_vars, lb, ub, options);

% 提取最优结果
best_Q_ind = best_params(1:n_ind_sources);
best_Q_traffic = best_params(n_ind_sources+1);
best_wind_angle = best_params(n_ind_sources+2);

fprintf('\n--- 优化结果 (V4) ---\n');
fprintf('最小平方和误差 (SSE): %.2f\n', min_sse);
for i = 1:n_ind_sources
    fprintf('工业源 %d (ID %d: %.1f, %.1f) 的最优强度: %.2e\n', i, ...
        industrial_sources.ID(i), industrial_sources.x(i), industrial_sources.y(i), best_Q_ind(i));
end
fprintf('交通线源最优强度 (Ql): %.2e\n', best_Q_traffic);
fprintf('最优主导风向角度: %.1f 度 (风吹向的方向，0为东，90为北)\n', mod(best_wind_angle, 360));

%% 5. 结果可视化
disp('正在生成结果可视化图(V4)...');

figure('Name', 'A区复合污染源分析(V4)', 'Position', [100 100 1000 800]);
hold on;
grid on;
box on;

% --- 绘制背景: 预测的污染浓度场 ---
[grid_x, grid_y] = meshgrid(linspace(x_range_A(1), x_range_A(2), 100), ...
                            linspace(y_range_A(1), y_range_A(2), 100));
grid_points = [grid_x(:), grid_y(:)];
predicted_conc_grid = calculate_concentration_revised(best_params, grid_points, industrial_sources, road_segments);
% 确保预测浓度不为负数，因为浓度不能为负
predicted_conc_grid(predicted_conc_grid < 0) = 0; 

contourf(grid_x, grid_y, reshape(predicted_conc_grid, size(grid_x)), 20, 'LineStyle', 'none');
h_cb = colorbar;
ylabel(h_cb, '预测的Pb浓度 (μg/g)');
caxis([0, max(obs_Pb_conc) * 1.1]); % 设定色标范围，留一点余量

% --- 绘制观测点 ---
scatter(data_A.x, data_A.y, 80, obs_Pb_conc, 'filled', 'MarkerEdgeColor', 'k');

% --- 绘制源和风向 ---
% 工业点源 (标记大小与强度相关，以直观展示其贡献)
Q_max = max(best_Q_ind);
if Q_max == 0 
    Q_max = 1; % 避免除以零或无穷小，如果所有源强都为0
end
marker_sizes = 100 + 400 * (best_Q_ind / Q_max); % 根据相对强度调整标记大小
scatter(industrial_sources.x, industrial_sources.y, marker_sizes, ...
    's', 'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'k', 'LineWidth', 1.5, 'AlphaData', 0.8);
% 在工业点源旁边添加ID
text(industrial_sources.x + 100, industrial_sources.y + 100, string(industrial_sources.ID), ... % 使用string()转换，更通用
    'FontSize', 10, 'FontWeight', 'bold', 'Color', 'k');

% 交通线源 (道路)
for i = 1:length(road_segments)
    plot(road_segments{i}(:,1), road_segments{i}(:,2), '--', 'Color', [0.9 0.9 0.1], 'LineWidth', 3);
end

% 绘制风向箭头 (从中心点出发，箭头方向是风吹向的方向)
center_x = mean(x_range_A);
center_y = mean(y_range_A);
wind_to_angle_rad = deg2rad(best_wind_angle); 
u_wind = cos(wind_to_angle_rad);
v_wind = sin(wind_to_angle_rad);
quiver(center_x, center_y, u_wind*1000, v_wind*1000, 0, 'c', 'LineWidth', 3, 'MaxHeadSize', 5);

% --- 图例和标签 ---
legend({'', '观测采样点', '工业源 (大小代表强度)', '交通线源', '反演的主导风'}, ...
        'Location', 'northwest', 'FontSize', 12);
title('A区多源贡献与动态风向反演 (修正版V4)', 'FontSize', 16, 'FontWeight', 'bold');
xlabel('X 坐标 (m)', 'FontSize', 12);
ylabel('Y 坐标 (m)', 'FontSize', 12);
axis(horzcat(x_range_A, y_range_A)); % 设置坐标轴范围
hold off;

%% ========================================================================
%                         辅助函数 (修正版)
% ========================================================================

function sse = calculate_sse_revised(params, obs_points, obs_conc, industrial_sources, road_segments)
    predicted_conc = calculate_concentration_revised(params, obs_points, industrial_sources, road_segments);
    predicted_conc(predicted_conc < 0) = 0; % 确保预测浓度不为负数
    sse = sum((predicted_conc - obs_conc).^2);
end

function C_total = calculate_concentration_revised(params, target_points, industrial_sources, road_segments)
    n_ind = height(industrial_sources);
    Q_ind = params(1:n_ind);
    Q_traffic = params(n_ind+1);
    wind_angle_deg = params(n_ind+2); % 风吹向的角度

    % 模型物理参数 (硬编码，可根据实际情况调整或作为优化参数)
    u = 2.5;  % m/s, 平均风速
    Hp = 50;  % m, 点源有效高度 (烟囱高度 + 抬升)
    
    % *** 关键参数：近源点处理阈值 ***
    % 如果目标点距离点源小于此距离，使用反距离衰减模型
    near_source_threshold = 200; % 米 (可以尝试100-500m)

    % --- 1. 计算所有交通线源的总贡献 ---
    C_line_total = zeros(size(target_points, 1), 1);
    for i = 1:length(road_segments)
        P1 = road_segments{i}(1,:);
        P2 = road_segments{i}(2,:);
        d_line = distance_point_to_segment(target_points, P1, P2);
        C_line_total = C_line_total + Q_traffic ./ (d_line + 1); % 累加贡献
    end
    
    % --- 2. 计算所有工业点源的总贡献 ---
    C_point_total = zeros(size(target_points, 1), 1);
    
    wind_to_angle_rad = deg2rad(wind_angle_deg);
    cos_a = cos(wind_to_angle_rad);
    sin_a = sin(wind_to_angle_rad);
    
    for i = 1:n_ind
        sp = [industrial_sources.x(i), industrial_sources.y(i)]; % 当前点源位置
        
        % 计算每个目标点相对于当前点源的笛卡尔距离
        dist_to_source = sqrt( (target_points(:,1) - sp(1)).^2 + (target_points(:,2) - sp(2)).^2 );
        
        % 根据距离选择扩散模型
        C_point_current = zeros(size(target_points, 1), 1);
        
        % --- 情况1: 目标点离源很近 (小于阈值) ---
        idx_near = find(dist_to_source <= near_source_threshold);
        if ~isempty(idx_near)
            % 使用简单的反距离衰减模型：浓度 = 源强 / (距离 + 1)
            % 加1是为了避免除以0，并给源点一个有限的大值
            C_point_current(idx_near) = Q_ind(i) ./ (dist_to_source(idx_near) + 1);
        end
        
        % --- 情况2: 目标点离源较远 (大于阈值)，使用高斯烟羽模型 ---
        idx_far = find(dist_to_source > near_source_threshold);
        if ~isempty(idx_far)
            % 提取远场目标点
            far_target_points = target_points(idx_far, :);

            % 计算这些点相对于源的位移
            delta_x_far = far_target_points(:,1) - sp(1);
            delta_y_far = far_target_points(:,2) - sp(2);
            
            % 坐标旋转，使新的x_rot轴与风向平行
            x_rot_far = delta_x_far * cos_a + delta_y_far * sin_a;
            y_rot_far = -delta_x_far * sin_a + delta_y_far * cos_a;
            
            % Pasquill-Gifford 扩散系数 (D类稳定度，城市环境)
            % 注意：x_rot_far在此处应已大于near_source_threshold，避免过小值
            sig_y_far = 0.15 * x_rot_far.^0.9; 
            sig_z_far = 0.10 * x_rot_far.^0.7;
            
            % 确保扩散系数不会太小
            min_sigma_val = 1; 
            sig_y_far(sig_y_far < min_sigma_val) = min_sigma_val;
            sig_z_far(sig_z_far < min_sigma_val) = min_sigma_val;

            % 高斯烟羽模型公式 (地面浓度，z=0)
            term1_far = Q_ind(i) ./ (pi * u * sig_y_far .* sig_z_far);
            term2_far = exp(-y_rot_far.^2 ./ (2 * sig_y_far.^2));
            term3_far = exp(-Hp^2 ./ (2 * sig_z_far.^2));
            C_point_far = term1_far .* term2_far .* term3_far;
            
            % 只有在源的下风向才会有污染物浓度，上风向浓度为0
            C_point_far(x_rot_far <= 0) = 0; 
            C_point_far(isnan(C_point_far) | isinf(C_point_far)) = 0;
            
            C_point_current(idx_far) = C_point_far;
        end
        
        C_point_total = C_point_total + C_point_current; % 累加所有点源的贡献
    end
    
    % --- 3. 计算总浓度 ---
    C_total = C_line_total + C_point_total;
end

% distance_point_to_segment 函数与之前版本相同
function d = distance_point_to_segment(pt, v, w)
    l2 = (v(1)-w(1))^2 + (v(2)-w(2))^2; 
    if l2 == 0 
        d = sqrt((pt(:,1)-v(1)).^2 + (pt(:,2)-v(2)).^2);
        return;
    end
    t = max(0, min(1, ((pt(:,1)-v(1)).*(w(1)-v(1)) + (pt(:,2)-v(2)).*(w(2)-v(2))) / l2));
    projection_x = v(1) + t.*(w(1)-v(1));
    projection_y = v(2) + t.*(w(2)-v(2));
    d = sqrt((pt(:,1)-projection_x).^2 + (pt(:,2)-projection_y).^2);
end