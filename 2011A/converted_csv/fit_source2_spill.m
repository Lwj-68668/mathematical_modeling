% fit_source2_spill.m
% 拟合污染源2: 中下部工业/事故源 (x≈14000, y≈2000)
% 目标元素: Hg (汞), 模型: 仅土地扩散 (假设为单次泄漏，主要在土壤中渗透)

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
obs_conc = data.Hg; % 观测元素为 Hg
background_hg = 35; % Hg 背景值 (ng/g)
obs_contrib = max(0, obs_conc - background_hg);
fprintf('数据加载与准备完成。\n');

%% 2. 模型定义与参数设置
% 污染源2: 工业/事故源
source_pos = [14000, 2000];
target_element = 'Hg';

% 待优化参数: [Qs, lambdas]
% Qs: 土地扩散源强度
% lambdas: 土地扩散衰减系数
initial_params = [15000, 0.005]; % 初始猜测
lower_bounds = [0,    1e-5];   % 参数下界
upper_bounds = [inf,  0.1];    % 参数上界

%% 3. 目标函数 (RMSE)
objective_func = @(params) calculate_rmse(params, X, Y, obs_contrib, source_pos);

%% 4. 优化求解
fprintf('开始使用 fmincon 进行参数优化...\n');
options = optimoptions('fmincon', 'Display', 'iter', 'Algorithm', 'sqp', ...
                       'MaxIterations', 500, 'MaxFunctionEvaluations', 10000);
[best_params, min_rmse] = fmincon(objective_func, initial_params, [], [], [], [], lower_bounds, upper_bounds, [], options);

%% 5. 结果展示
fprintf('\n--- 优化完成 ---\n');
fprintf('污染源: 工业/事故源2 (位于 [%.0f, %.0f])\n', source_pos(1), source_pos(2));
fprintf('目标元素: %s\n', target_element);
fprintf('最小RMSE: %.4f\n', min_rmse);
fprintf('\n--- 最优参数 ---\n');
fprintf('土地扩散源强度 (Qs): %.2f\n', best_params(1));
fprintf('土地扩散衰减系数 (lambda_s): %.6f\n', best_params(2));

%% 6. 可视化对比 (推荐添加)
[grid_x, grid_y] = meshgrid(linspace(min(X), max(X), 200), linspace(min(Y), max(Y), 200));
pred_grid = predict_concentration(best_params, grid_x(:), grid_y(:), source_pos);
pred_grid = reshape(pred_grid, size(grid_x));

figure('Name', 'Source 2: Industrial Spill (Hg) Prediction Map');
subplot(1, 2, 1);
contourf(grid_x, grid_y, pred_grid, 20, 'LineStyle', 'none');
hold on;
scatter(X, Y, 40, obs_contrib, 'filled', 'MarkerEdgeColor', 'k', 'DisplayName', '观测点');
plot(source_pos(1), source_pos(2), 'rp', 'MarkerSize', 15, 'LineWidth', 2, 'DisplayName', '污染源2中心');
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

% ---- 模型函数定义 ----

function rmse = calculate_rmse(params, X_data, Y_data, obs_contrib_data, source_pos_data)
    pred_contrib = predict_concentration(params, X_data, Y_data, source_pos_data);
    pred_contrib = max(0, pred_contrib);
    rmse = sqrt(mean((pred_contrib - obs_contrib_data).^2));
end

function pred_contrib = predict_concentration(params, X_data, Y_data, source_pos_data)
    % 解包参数
    Qs = params(1);
    lambdas = params(2);
    
    % 计算点到污染源的相对坐标和距离
    dx = X_data - source_pos_data(1);
    dy = Y_data - source_pos_data(2);
    r = sqrt(dx.^2 + dy.^2);
    
    % 土地扩散模型 (指数衰减)
    C_soil = Qs * exp(-lambdas * r);
    pred_contrib = C_soil;
end