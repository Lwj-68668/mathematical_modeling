% fit_source3_traffic.m
% 拟合污染源3: 中左部交通源 (x≈3300, y≈6000)
% 目标元素: Cu (铜), 模型: 土地扩散 + 弱风力传播 (模拟交通扬尘)

clear; clc; close all;

%% 1. 数据加载与准备 (已修正，与第一个脚本相同)
fprintf('正在加载数据...\n');
opts_loc = detectImportOptions('attachment1.csv');
opts_conc = detectImportOptions('attachment2.csv');

loc_data = readtable('attachment1.csv', opts_loc);
conc_data = readtable('attachment2.csv', opts_conc);

loc_data.Properties.VariableNames = {'ID', 'x', 'y', 'altitude', 'func_area'};
conc_data.Properties.VariableNames = {'ID', 'As', 'Cd', 'Cr', 'Cu', 'Hg', 'Ni', 'Pb', 'Zn'};

data = innerjoin(loc_data, conc_data, 'Keys', 'ID');

X = data.x;
Y = data.y;
obs_conc = data.Cu; % <<< 注意：这里修改为 Cu (铜)
background_cu = 13.2; % Cu 背景值 (μg/g) <<< 注意：这里修改为 Cu 的背景值
obs_contrib = max(0, obs_conc - background_cu);
fprintf('数据加载与准备完成。\n');

%% 2. 模型定义与参数设置
% 污染源3: 交通源
source_pos = [3300, 6000];
target_element = 'Cu'; % 目标元素为铜

% 待优化参数: [Qs, lambdas, Qw, sigma_y, theta_w]
initial_params = [1000, 0.001, 100,  500,  pi/2]; % 初始猜测
lower_bounds = [0,    1e-5,  0,    100,  0];
upper_bounds = [inf,  0.1,   inf,  5000, 2*pi];

%% 3. 目标函数 (RMSE)
objective_func = @(params) calculate_rmse(params, X, Y, obs_contrib, source_pos);

%% 4. 优化求解
fprintf('开始使用 fmincon 进行参数优化...\n');
options = optimoptions('fmincon', 'Display', 'iter', 'Algorithm', 'sqp', ...
                       'MaxIterations', 500, 'MaxFunctionEvaluations', 10000);
[best_params, min_rmse] = fmincon(objective_func, initial_params, [], [], [], [], lower_bounds, upper_bounds, [], options);

%% 5. 结果展示
fprintf('\n--- 优化完成 ---\n');
fprintf('污染源: 交通源3 (位于 [%.0f, %.0f])\n', source_pos(1), source_pos(2));
fprintf('目标元素: %s\n', target_element);
fprintf('最小RMSE: %.4f\n', min_rmse);
fprintf('\n--- 最优参数 ---\n');
fprintf('土地扩散源强度 (Qs): %.2f\n', best_params(1));
fprintf('土地扩散衰减系数 (lambda_s): %.6f\n', best_params(2));
fprintf('风力传播源强度 (Qw): %.2f\n', best_params(3));
fprintf('侧风向扩散系数 (sigma_y): %.2f\n', best_params(4));
fprintf('年均风向 (theta_w): %.2f 弧度 (%.2f 度)\n', best_params(5), rad2deg(best_params(5)));

%% 6. 可视化对比 (推荐添加)
[grid_x, grid_y] = meshgrid(linspace(min(X), max(X), 200), linspace(min(Y), max(Y), 200));
pred_grid = predict_concentration(best_params, grid_x(:), grid_y(:), source_pos);
pred_grid = reshape(pred_grid, size(grid_x));

figure('Name', 'Source 3: Traffic (Cu) Prediction Map');
subplot(1, 2, 1);
contourf(grid_x, grid_y, pred_grid, 20, 'LineStyle', 'none');
hold on;
scatter(X, Y, 40, obs_contrib, 'filled', 'MarkerEdgeColor', 'k', 'DisplayName', '观测点');
plot(source_pos(1), source_pos(2), 'rp', 'MarkerSize', 15, 'LineWidth', 2, 'DisplayName', '污染源3中心');
colorbar;
title(sprintf('模型预测污染分布 (%s)', target_element));
xlabel('X (m)'); ylabel('Y (m)');
axis equal tight;
legend('Location', 'best');
grid on;

subplot(1, 2, 2);
scatter(obs_contrib, predict_concentration(best_params, X, Y, source_pos), 'filled');
hold on;
max_val = max([obs_contrib; predict_concentration(best_params, X, Y, source_pos)]);
plot([0, max_val], [0, max_val], 'r--', 'LineWidth', 1.5);
xlabel('观测污染贡献值');
ylabel('预测污染贡献值');
title(sprintf('预测值 vs 观测值 (%s)', target_element));
grid on;

% ---- 模型函数定义 (与第一个脚本相同) ----

function rmse = calculate_rmse(params, X_data, Y_data, obs_contrib_data, source_pos_data)
    pred_contrib = predict_concentration(params, X_data, Y_data, source_pos_data);
    pred_contrib = max(0, pred_contrib);
    rmse = sqrt(mean((pred_contrib - obs_contrib_data).^2));
end

function pred_contrib = predict_concentration(params, X_data, Y_data, source_pos_data)
    Qs = params(1); lambdas = params(2);
    Qw = params(3); sigma_y = params(4); theta_w = params(5); % 风向（弧度）
    
    dx = X_data - source_pos_data(1);
    dy = Y_data - source_pos_data(2);
    r = sqrt(dx.^2 + dy.^2);
    C_soil = Qs * exp(-lambdas * r);
    
    x_prime = dx .* cos(theta_w) + dy .* sin(theta_w);
    y_prime = -dx .* sin(theta_w) + dy .* cos(theta_w);
    
    C_wind = zeros(size(X_data));
    downwind_idx = x_prime > 0;
    C_wind(downwind_idx) = Qw * exp(- (y_prime(downwind_idx).^2) / (2 * sigma_y^2)) .* exp(-0.0005 * x_prime(downwind_idx));

    pred_contrib = C_soil + C_wind;
end