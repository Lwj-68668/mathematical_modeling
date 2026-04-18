% fit_source1_industrial.m
% 拟合污染源1: 左下角工业源 (x≈2500, y≈3000)
% 目标元素: Hg (汞), 模型: 土地扩散 + 风力传播

clear; clc; close all;

%% 1. 数据加载与准备 (已修正)
fprintf('正在加载数据...\n');
% 为readtable提供额外的选项，告诉它第一行是表头
opts_loc = detectImportOptions('attachment1.csv');
opts_conc = detectImportOptions('attachment2.csv');

loc_data = readtable('attachment1.csv', opts_loc);
conc_data = readtable('attachment2.csv', opts_conc);

% --- 关键修正：重命名列 ---
% 将自动生成的复杂列名替换为简单、统一的名称
loc_data.Properties.VariableNames = {'ID', 'x', 'y', 'altitude', 'func_area'};
conc_data.Properties.VariableNames = {'ID', 'As', 'Cd', 'Cr', 'Cu', 'Hg', 'Ni', 'Pb', 'Zn'};

% 使用 'ID' 作为键连接两个表
data = join(loc_data, conc_data, 'Keys', 'ID');

% 您可以取消下面的注释来查看新的、干净的列名
% disp(data.Properties.VariableNames);

% 提取所需数据 (使用新的列名)
X = data.x;
Y = data.y;
obs_conc = data.Hg; % 观测浓度
background_hg = 35; % Hg 背景值 (ng/g)

% 减去背景值，得到污染贡献
obs_contrib = max(0, obs_conc - background_hg);

%% 2. 模型定义与参数设置 (这部分无需修改)
% ... (以下部分与之前完全相同) ...
source_pos = [2500, 3000];
target_element = 'Hg';

initial_params = [5000, 0.002, 10000, 1000, pi/4];
lower_bounds = [0,    1e-5,  0,    100,  0];
upper_bounds = [inf,  0.1,   inf,  5000, 2*pi];

%% 3. 目标函数 (RMSE)
objective_func = @(params) calculate_rmse(params, X, Y, obs_contrib, source_pos);

%% 4. 优化求解
fprintf('开始使用 fmincon 进行参数优化...\n');
options = optimoptions('fmincon', 'Display', 'iter', 'Algorithm', 'sqp');
[best_params, min_rmse] = fmincon(objective_func, initial_params, [], [], [], [], lower_bounds, upper_bounds, [], options);

%% 5. 结果展示
fprintf('\n--- 优化完成 ---\n');
fprintf('污染源: 工业源1 (位于 [%.0f, %.0f])\n', source_pos(1), source_pos(2));
fprintf('目标元素: %s\n', target_element);
fprintf('最小RMSE: %.4f\n', min_rmse);
fprintf('\n--- 最优参数 ---\n');
fprintf('土地扩散源强度 (Qs): %.2f\n', best_params(1));
fprintf('土地扩散衰减系数 (lambda_s): %.6f\n', best_params(2));
fprintf('风力传播源强度 (Qw): %.2f\n', best_params(3));
fprintf('侧风向扩散系数 (sigma_y): %.2f\n', best_params(4));
fprintf('年均风向 (theta_w): %.2f 度\n', rad2deg(best_params(5)));

%% 6. 可视化对比 (可选，但强烈推荐)
[grid_x, grid_y] = meshgrid(linspace(min(X), max(X), 200), linspace(min(Y), max(Y), 200));
pred_grid = predict_concentration(best_params, grid_x(:), grid_y(:), source_pos);
pred_grid = reshape(pred_grid, size(grid_x));

figure('Name', 'Source 1: Industrial (Hg) Prediction');
subplot(1, 2, 1);
contourf(grid_x, grid_y, pred_grid, 20, 'LineStyle', 'none');
hold on;
scatter(X, Y, 20, obs_contrib, 'filled', 'MarkerEdgeColor', 'k');
plot(source_pos(1), source_pos(2), 'rp', 'MarkerSize', 15, 'LineWidth', 2);
colorbar;
title('模型预测污染分布及观测点');
xlabel('X (m)'); ylabel('Y (m)');
axis equal;

subplot(1, 2, 2);
scatter(obs_contrib, predict_concentration(best_params, X, Y, source_pos), 'filled');
hold on;
plot([0, max(obs_contrib)], [0, max(obs_contrib)], 'r--');
xlabel('观测污染贡献值');
ylabel('预测污染贡献值');
title('预测值 vs 观测值');
grid on;

% ---- 模型函数定义 ----
function rmse = calculate_rmse(params, X, Y, obs_contrib, source_pos)
    pred_contrib = predict_concentration(params, X, Y, source_pos);
    rmse = sqrt(mean((pred_contrib - obs_contrib).^2));
end

function pred_contrib = predict_concentration(params, X, Y, source_pos)
    Qs = params(1); lambdas = params(2);
    Qw = params(3); sigma_y = params(4); theta_w = params(5);
    dx = X - source_pos(1); dy = Y - source_pos(2);
    r = sqrt(dx.^2 + dy.^2);
    C_soil = Qs * exp(-lambdas * r);
    x_prime = dx * cos(theta_w) + dy * sin(theta_w);
    y_prime = -dx * sin(theta_w) + dy * cos(theta_w);
    C_wind = zeros(size(X));
    downwind_idx = x_prime > 0;
    C_wind(downwind_idx) = Qw * exp(- (y_prime(downwind_idx).^2) / (2 * sigma_y^2)) .* exp(-0.0005 * x_prime(downwind_idx));
    pred_contrib = C_soil + C_wind;
end