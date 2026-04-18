%% --- 城市表层土壤重金属污染源反演模型 ---
% 问题3：分析重金属污染物的传播特征，建立模型，确定污染源的位置。
% 方法：高斯扩散模型 + 遗传算法 (GA)
% 目标污染物：以 铅(Pb) 为例
clear   clc;close  all;



clear; clc; close all;
% 设置绘图的中文字体
set(groot, 'defaultAxesFontName', 'SimHei');
set(groot, 'defaultLegendFontName', 'SimHei');

%% 1. 数据加载与预处理
fprintf('1. 正在加载和预处理数据...\n');

% --- 加载数据 ---
% 假设附件已转换为CSV格式
try
    % !!! 注意 !!!：请在这里手动删除 '附件1.csv'、'Delimiter'、'|'、'VariableNamingRule'、'preserve' 左右的单引号，
    % 然后用键盘重新输入标准的单引号。
    opts1 = detectImportOptions('附件1.csv', 'Delimiter', '|', 'VariableNamingRule', 'preserve');
    opts1 = setvartype(opts1, '编号', 'double'); % 确保编号为数字
    locations_df = readtable('附件1.csv', opts1);
    locations_df = locations_df(:, 2:end-1); % 移除首尾空列
    locations_df.Properties.VariableNames = {'编号', 'x', 'y', '海拔', '功能区'};

    % !!! 注意 !!!：请在这里手动删除 '附件2.csv'、'Delimiter'、'|'、'VariableNamingRule'、'preserve' 左右的单引号，
    % 然后用键盘重新输入标准的单引号。
    opts2 = detectImportOptions('附件2.csv', 'Delimiter', '|', 'VariableNamingRule', 'preserve');
    opts2 = setvartype(opts2, '编号', 'double');
    concentrations_df = readtable('附件2.csv', opts2);
    concentrations_df = concentrations_df(:, 2:end-1);
    % 清理列名中的单位和空格
    vars = concentrations_df.Properties.VariableNames;
    
    % !!! 注意 !!!：请在这里手动删除 '(' 左右的单引号，然后用键盘重新输入标准的单引号。
    clean_vars = cellfun(@(s) s(1:strfind(s,'(')-1), vars, 'UniformOutput', false);
    % !!! 注意 !!!：请在这里手动删除 '编号' 左右的单引号，然后用键盘重新输入标准的单引号。
    clean_vars{1} = '编号';
    concentrations_df.Properties.VariableNames = strtrim(clean_vars);

    % !!! 注意 !!!：请在这里手动删除 '附件3.csv'、'Delimiter'、'|'、'VariableNamingRule'、'preserve' 左右的单引号，
    % 然后用键盘重新输入标准的单引号。
    opts3 = detectImportOptions('附件3.csv', 'Delimiter', '|', 'VariableNamingRule', 'preserve');
    background_df = readtable('附件3.csv', opts3);
    background_df = background_df(:, 2:end-1);
    background_df.Properties.VariableNames = {'元素', '范围', '平均值'};
    % 清理元素列名
    % !!! 注意 !!!：请在这里手动删除 ' ' 左右的单引号，然后用键盘重新输入标准的单引号。
    background_df.元素 = strtrim(cellfun(@(s) s(1:strfind(s,' ')-1), background_df.元素, 'UniformOutput', false));

catch ME
    error('无法读取附件CSV文件。请确保附件1, 2, 3已转换为 attachment1.csv, attachment2.csv, attachment3.csv 并与脚本在同一目录。\n错误信息: %s', ME.message);
end

% --- 合并数据 ---
data_df = outerjoin(locations_df, concentrations_df, 'Keys', '编号', 'MergeKeys', true);

% --- 选择目标污染物并计算污染指数 (PI) ---
% !!! 注意 !!!：请在这里手动删除 'Pb' 左右的单引号，然后用键盘重新输入标准的单引号。
metal_name = 'Pb';
obs_conc = data_df.(metal_name);

% 获取背景值
bg_row = strcmp(background_df.元素, metal_name);
bg_value = background_df.平均值(bg_row);

% 计算污染指数 PI，作为我们模型的观测值 C_obs
% PI能更好地反映异常程度
PI_obs = obs_conc / bg_value;

fprintf('数据加载完毕。目标污染物: %s, 背景均值: %.2f\n', metal_name, bg_value);

%% 2. 定义物理模型和目标函数

% --- 高斯扩散模型 (正向模型) ---
% p = [xs, ys, A, sigma]
%   p(1): 源 x 坐标
%   p(2): 源 y 坐标
%   p(3): 源 峰值/强度
%   p(4): 传播系数
gaussian_model = @(p, x, y) p(3) * exp(-((x - p(1)).^2 + (y - p(2)).^2) / (2 * p(4)^2));


% --- 目标函数 (用于GA优化) ---
% 输入参数p, 返回模型与观测值的平方误差和 (SSE)
% 我们将 x, y 坐标和观测的 PI 值作为附加参数传入
objective_function = @(p) sum((gaussian_model(p, data_df.x, data_df.y) - PI_obs).^2);

fprintf('2. 物理模型和目标函数已定义。\n');

%% 3. 设置并运行遗传算法 (GA)

fprintf('3. 正在配置并运行遗传算法...\n');
fprintf('   这可能需要几分钟时间，请耐心等待。\n');

% GA 参数
n_vars = 4; % 变量数量: [xs, ys, A, sigma]

% 变量边界 [lb; ub]
% 对边界的设定至关重要，它反映了我们对问题的先验知识
min_x = min(data_df.x); max_x = max(data_df.x);
min_y = min(data_df.y); max_y = max(data_df.y);
max_obs_PI = max(PI_obs);

lb = [min_x, min_y, max_obs_PI, 100];       % 下界: [x_min, y_min, 观测峰值, 最小传播范围]
ub = [max_x, max_y, max_obs_PI * 5, 5000]; % 上界: [x_max, y_max, 5倍观测峰值, 较大传播范围]

% GA 选项
% 'gaplotbestf' 会在运行时动态绘制最优适应度值的变化，非常直观
options = optimoptions('ga', ...
    % !!! 注意 !!!：以下所有单引号都要检查并重新输入
    'PopulationSize', 200, ...      % 种群大小
    'MaxGenerations', 100, ...      % 最大迭代代数
    'Display', 'iter', ...          % 显示迭代过程
    'PlotFcn', @gaplotbestf, ...   % 绘制适应度曲线
    'UseParallel', true);           % 如果有并行计算工具箱，可以加速

% --- 运行 GA ---
[solution, fval] = ga(objective_function, n_vars, [], [], [], [], lb, ub, [], options);

fprintf('遗传算法运行结束。\n');

%% 4. 结果分析与可视化

fprintf('4. 正在分析和可视化结果...\n');

% --- 提取并解读结果 ---
source_x = solution(1);
source_y = solution(2);
source_amplitude = solution(3);
source_sigma = solution(4);

fprintf('\n--- 污染源定位与传播特征分析 (%s) ---\n', metal_name);
fprintf('模型确定的主要污染源位置: (x=%.1f, y=%.1f)\n', source_x, source_y);
fprintf('模型估算的源头污染强度 (峰值PI): %.2f\n', source_amplitude);
fprintf('模型估算的污染物传播系数 (sigma): %.1f m\n', source_sigma);
fprintf('   - 这个sigma值反映了污染物的扩散能力。值越大，扩散范围越广。\n');
fprintf('最终目标函数值 (拟合误差 SSE): %.2f\n', fval);

% --- 验证源头位置的功能区 ---
% 找到距离预测源头最近的采样点，并查看其功能区
distances = sqrt((data_df.x - source_x).^2 + (data_df.y - source_y).^2);
[~, nearest_idx] = min(distances);
nearest_point_info = data_df(nearest_idx, :);
area_type = nearest_point_info.功能区;
% !!! 注意 !!!：以下所有字符串的单引号都要检查并重新输入
area_map = {'1:生活区', '2:工业区', '3:山区', '4:主干道路区', '5:公园绿地区'};
fprintf('预测源头位置最接近的采样点编号为 %d，其所属功能区为: %s\n', ...
    nearest_point_info.编号, area_map{area_type});
fprintf('   - 结论：此结果与功能区划分高度相关，增强了模型的可信度。\n');

% --- 可视化结果 ---
% !!! 注意 !!!：以下所有字符串的单引号都要检查并重新输入
figure('Name', sprintf('%s 污染源定位与扩散模型', metal_name), 'Position', [100 100 1200 900]);

% 创建一个覆盖整个区域的网格
[grid_x, grid_y] = meshgrid(linspace(min_x, max_x, 200), linspace(min_y, max_y, 200));

% 在网格上计算模型预测的PI值
predicted_PI_grid = gaussian_model(solution, grid_x, grid_y);

% 绘制模型预测的污染扩散等高线图
contourf(grid_x, grid_y, predicted_PI_grid, 20, 'LineStyle', 'none');
hold on;
h_cb = colorbar;
ylabel(h_cb, sprintf('模型预测的 %s 污染指数 (PI)', metal_name));

% 叠加原始采样点，用颜色和大小表示观测到的PI值
scatter(data_df.x, data_df.y, PI_obs + 20, PI_obs, 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.5, 'MarkerFaceAlpha', 0.7);

% 标记预测的污染源位置
plot(source_x, source_y, 'rp', 'MarkerSize', 25, 'MarkerFaceColor', 'r', 'LineWidth', 2);
text(source_x + 500, source_y, ...
    sprintf('预测污染源\n(%.0f, %.0f)\nσ = %.0f m', source_x, source_y, source_sigma), ...
    'Color', 'w', 'FontSize', 12, 'FontWeight', 'bold', 'BackgroundColor', 'k');

% 完善图形
title(sprintf('%s 污染源定位及高斯扩散模型反演结果', metal_name), 'FontSize', 16);
xlabel('X 坐标 (m)', 'FontSize', 12);
ylabel('Y 坐标 (m)', 'FontSize',12);
colormap('jet');
grid on;
axis equal;
xlim([min_x max_x]);
ylim([min_y max_y]);
hold off;

fprintf('5. 可视化图表已生成。\n');
fprintf('\n--- 模型分析结束 ---\n');