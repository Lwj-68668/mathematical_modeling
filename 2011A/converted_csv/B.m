% =========================================================================
% 2011年数学建模国赛A题 - B区交通线源分析
%
% 核心方法:
% 1. 定义B区(东北部交通污染带)的地理范围。
% 2. 将B区内的所有主干道路点(功能区4)连接成一条分段折线，作为污染线源。
% 3. 建立一个简化的线源传播模型: C_pred = Ql / (d + 1) + C_bg。
%    - Ql: 线源排放强度 (待优化)
%    - C_bg: 区域背景浓度 (待优化)
%    - d: 采样点到道路折线的最近距离
% 4. 使用 lsqnonlin 优化算法，以实测的Pb浓度为目标，求解最优的 Ql 和 C_bg。
% 5. 可视化分析结果，包括预测的污染场和反演的源参数。
%
% 作者: AI 模型
% 日期: 2023-10-27
% =========================================================================

clear; clc; close all;

%% 1. 数据加载与合并
try
    opts1 = detectImportOptions('attachment1.csv');
    opts1.VariableNames = {'ID', 'x', 'y', 'Altitude', 'FuncArea'};
    data1 = readtable('attachment1.csv', opts1);

    opts2 = detectImportOptions('attachment2.csv');
    opts2.VariableNames = {'ID', 'As', 'Cd', 'Cr', 'Cu', 'Hg', 'Ni', 'Pb', 'Zn'};
    data2 = readtable('attachment2.csv', opts2);

    data_full = outerjoin(data1, data2, 'Keys', 'ID', 'MergeKeys', true);
    disp('附件1和附件2的数据加载与合并完成。');
catch ME
    error('无法找到或读取CSV文件。请确保 attachment1.csv 和 attachment2.csv 在当前工作目录中。');
end


%% 2. 定义B区范围和提取相关数据
% 根据题目描述和数据分布，B区是东北部的一个交通污染带
x_range_B = [8000, 18000];
y_range_B = [8000, 14000];

% 筛选出B区的所有采样点
is_in_B = data_full.x >= x_range_B(1) & data_full.x <= x_range_B(2) & ...
            data_full.y >= y_range_B(1) & data_full.y <= y_range_B(2);
data_B = data_full(is_in_B, :);

% 提取观测点坐标和目标污染物(Pb)浓度
obs_points = [data_B.x, data_B.y];
obs_Pb_conc = data_B.Pb;

fprintf('已定义B区范围，共筛选出 %d 个采样点进行分析。\n', height(data_B));

%% 3. 定义污染线源 (道路)
% 筛选B区内的功能区为4 (主干道路区) 的点
road_points_B = data_B(data_B.FuncArea == 4, :);
% 按x坐标排序，以确定道路的走向
road_points_B = sortrows(road_points_B, 'x');

% 将排序后的道路点连接成一系列线段
road_segments = cell(height(road_points_B)-1, 1);
for i = 1:height(road_points_B)-1
    road_segments{i} = [road_points_B.x(i), road_points_B.y(i); ...
                        road_points_B.x(i+1), road_points_B.y(i+1)];
end

if isempty(road_segments)
    error('在定义的B区内未找到任何主干道路点 (功能区4)，无法进行线源分析。');
end

fprintf('已根据 %d 个道路点构建了 %d 段道路作为污染线源。\n', ...
    height(road_points_B), length(road_segments));


%% 4. 定义模型和目标函数
% 优化变量: params = [Ql, C_bg]
% Ql: 线源强度
% C_bg: 背景浓度
objectiveFunction = @(params) (lineSourceModel(params, obs_points, road_segments) - obs_Pb_conc);

disp('线源传播模型和优化目标函数已定义。');


%% 5. 优化求解
% 设置初始猜测值和参数边界
params0 = [1000, 25]; % 初始猜测 [Ql, C_bg]
lb = [0, 0];         % 下界 (强度和背景浓度不能为负)
ub = [inf, inf];     % 上界

% 使用 lsqnonlin 进行最小二乘优化
options = optimoptions('lsqnonlin', 'Display', 'iter');
disp('开始使用 lsqnonlin 算法进行优化...');
[best_params, resnorm] = lsqnonlin(objectiveFunction, params0, lb, ub, options);

% 提取最优结果
best_Ql = best_params(1);
best_C_bg = best_params(2);
min_sse = resnorm; % resnorm 就是残差平方和

fprintf('\n--- 优化结果 ---\n');
fprintf('最小平方和误差 (SSE): %.2f\n', min_sse);
fprintf('反演的交通线源相对强度 (Ql): %.2f\n', best_Ql);
fprintf('反演的区域背景浓度 (C_bg): %.2f μg/g\n', best_C_bg);

%% 6. 结果可视化
disp('正在生成B区分析结果可视化图...');

figure('Name', 'B区交通线源分析', 'Position', [100 100 1000 800]);
hold on;
grid on;
box on;

% --- 绘制背景: 预测的污染浓度场 ---
[grid_x, grid_y] = meshgrid(linspace(x_range_B(1), x_range_B(2), 100), ...
                            linspace(y_range_B(1), y_range_B(2), 100));
grid_points = [grid_x(:), grid_y(:)];
predicted_conc_grid = lineSourceModel(best_params, grid_points, road_segments);

contourf(grid_x, grid_y, reshape(predicted_conc_grid, size(grid_x)), 20, 'LineStyle', 'none');
h_cb = colorbar;
ylabel(h_cb, '模型预测的Pb浓度 (μg/g)');
colormap('jet');
caxis([min(obs_Pb_conc), max(obs_Pb_conc)]); % 使用观测数据的范围作为色标

% --- 绘制观测点 (真实数据) ---
% 使用散点图，点的大小和颜色反映真实Pb浓度
scatter(data_B.x, data_B.y, 60, obs_Pb_conc, 'filled', 'MarkerEdgeColor', 'k');

% --- 绘制反演的污染源 (道路) ---
for i = 1:length(road_segments)
    plot(road_segments{i}(:,1), road_segments{i}(:,2), 'w-', 'LineWidth', 4);
    plot(road_segments{i}(:,1), road_segments{i}(:,2), 'r--', 'LineWidth', 2);
end

% --- 图例和标签 ---
title_str = sprintf('B区交通线源分析: Ql = %.1f, C_{bg} = %.1f μg/g', best_Ql, best_C_bg);
title(title_str, 'FontSize', 16, 'FontWeight', 'bold');
xlabel('X 坐标 (m)', 'FontSize', 12);
ylabel('Y 坐标 (m)', 'FontSize', 12);
legend({'预测浓度场', '观测采样点 (颜色代表实测浓度)', '反演的污染线源'}, ...
        'Location', 'northwest', 'FontSize', 12, 'Color', [1 1 1]);
axis(horzcat(x_range_B, y_range_B));
hold off;

%% ========================================================================
%                         辅助函数
% ========================================================================

function C_pred = lineSourceModel(params, target_points, road_segments)
    % 从参数向量中解析出模型参数
    Ql = params(1);
    C_bg = params(2);
    
    % 计算每个目标点到整个道路折线的最近距离
    d = distance_point_to_polyline(target_points, road_segments);
    
    % 应用简化的线源模型
    % 在分母上加1是为了避免当点在直线上时出现除以零的错误
    C_pred = Ql ./ (d + 1) + C_bg;
end


function min_dist = distance_point_to_polyline(points, segments)
    % 计算每个点到所有线段的距离，并找出最小值
    num_points = size(points, 1);
    num_segments = length(segments);
    
    all_dists = zeros(num_points, num_segments);
    
    for i = 1:num_segments
        P1 = segments{i}(1,:);
        P2 = segments{i}(2,:);
        all_dists(:, i) = distance_point_to_segment(points, P1, P2);
    end
    
    % 对每个点，取其到所有线段距离中的最小值
    min_dist = min(all_dists, [], 2);
end


function d = distance_point_to_segment(pt, v, w)
    % 计算点(pt)到线段(v-w)的距离
    % pt可以是一个 N x 2 的矩阵，v和w是 1 x 2 的向量
    l2 = (v(1)-w(1))^2 + (v(2)-w(2))^2;
    if l2 == 0 % v和w是同一个点
        d = sqrt((pt(:,1)-v(1)).^2 + (pt(:,2)-v(2)).^2);
        return;
    end
    
    % t 是点pt在线段vw所在直线上的投影位置参数
    % t=0 -> 投影在v; t=1 -> 投影在w; 0<t<1 -> 投影在线段上
    t = max(0, min(1, ((pt(:,1)-v(1)).*(w(1)-v(1)) + (pt(:,2)-v(2)).*(w(2)-v(2))) / l2));
    
    % 计算投影点的坐标
    projection_x = v(1) + t.*(w(1)-v(1));
    projection_y = v(2) + t.*(w(2)-v(2));
    
    % 计算点到投影点的距离，即最短距离
    d = sqrt((pt(:,1)-projection_x).^2 + (pt(:,2)-projection_y).^2);
end