% =========================================================================
% 2011年数学建模国赛A题 - C区污染源定位分析 (径向扩散模型版)
%
% 核心方法:
% 1. 基于“C区污染呈正圆形”的观察，放弃带风向的高斯烟羽模型。
% 2. 采用径向扩散模型，假设浓度仅与离源中心的距离有关。
%    C(r) = Q * exp(-r^2 / (2*sigma^2)) + C_bg
% 3. 优化变量为污染源的[x坐标, y坐标, 峰值浓度Q, 展布参数sigma, 局部背景C_bg]。
% 4. 使用粒子群算法(particleswarm)进行全局优化。
% 5. 可视化溯源结果，展示反演的圆形污染场、观测点和源中心。
%
% 作者: AI 模型 (根据用户反馈修正)
% 日期: 2023-10-27
% =========================================================================

%% 0. 环境设置 (确保中文兼容性)
clear; clc; close all;
feature('DefaultCharacterSet', 'UTF-8');
disp('MATLAB环境已设置为UTF-8，以支持中文。');

%% 1. 数据加载与预处理
try
    opts1 = detectImportOptions('attachment1.csv', 'Encoding', 'UTF-8');
    opts1.VariableNames = {'ID', 'x', 'y', 'Altitude', 'FuncArea'};
    data1 = readtable('attachment1.csv', opts1);

    opts2 = detectImportOptions('attachment2.csv', 'Encoding', 'UTF-8');
    opts2.VariableNames = {'ID', 'As', 'Cd', 'Cr', 'Cu', 'Hg', 'Ni', 'Pb', 'Zn'};
    data2 = readtable('attachment2.csv', opts2);
    
    data_full = outerjoin(data1, data2, 'Keys', 'ID', 'MergeKeys', true);
    disp('附件1和附件2数据加载与合并成功。');
catch ME
    error('数据文件读取失败，请确保 attachment1.csv 和 attachment2.csv 在当前路径下，且为UTF-8编码。错误信息: %s', ME.message);
end

%% 2. 定义并筛选C区数据
% 修改 C区定义范围 (缩小，聚焦 ID 135 附近)
x_range_C = [21000, 23500]; % 调整为更小范围，包含ID 135及其周边
y_range_C = [11000, 13500]; % 调整为更小范围，包含ID 135及其周边

% 修改优化参数的上下限，使其更合理地围绕可能的高峰值和较小影响范围
% 根据 ID 135 的 Cr 浓度 173.34，将 Q 的上限提高

is_in_C = data_full.x >= x_range_C(1) & data_full.x <= x_range_C(2) & ...
            data_full.y >= y_range_C(1) & data_full.y <= y_range_C(2);
data_C = data_full(is_in_C, :);

obs_points = [data_C.x, data_C.y];
obs_Cr_conc = data_C.Cr; % 选择Cr作为特征污染物

fprintf('已定义C区，共筛选出 %d 个采样点进行分析。\n', height(data_C));
fprintf('其中Cr浓度最高的点 (ID %d) 浓度为 %.2f μg/g。\n', ...
    data_C.ID(obs_Cr_conc == max(obs_Cr_conc)), max(obs_Cr_conc));

%% 3. 定义径向扩散模型和优化目标函数
% 目标函数，用于粒子群优化
% params = [xs, ys, Q, sigma, C_bg]
objectiveFunction = @(params) calculate_sse_radial(params, obs_points, obs_Cr_conc);
disp('径向扩散模型和优化目标函数定义完成。');

%% 4. 优化求解
n_vars = 5; % 待优化变量的数量: xs, ys, Q, sigma, C_bg

% --- 约束条件 (搜索边界) ---
lb_x = x_range_C(1); ub_x = x_range_C(2); % 源 x坐标
lb_y = y_range_C(1); ub_y = y_range_C(2); % 源 y坐标
lb_Q = 0; ub_Q = 300; % 峰值浓度 Q (μg/g), 可以更高一些
% 既然污染更集中，sigma应该更小，但也不能太小，至少要覆盖几个采样点之间的距离
lb_sigma = 100; ub_sigma = 1000; % 展布参数 sigma (m)
% 局部背景浓度保持不变，因为它应该是该区域未受污染时的基线水平
lb_C_bg = 0; ub_C_bg = 40; % 局部背景浓度 (μg/g), 略宽泛些，背景可能低于附件3平均值

lb = [lb_x, lb_y, lb_Q, lb_sigma, lb_C_bg];
ub = [ub_x, ub_y, ub_Q, ub_sigma, ub_C_bg];

% --- 使用粒子群算法进行全局优化 ---
options = optimoptions('particleswarm', 'Display', 'iter', 'SwarmSize', 200, 'MaxIterations', 500, 'HybridFcn', @fmincon);
disp('开始使用粒子群算法进行全局优化...');
rng default; % 设置随机数种子，使结果可复现
[best_params, min_sse] = particleswarm(objectiveFunction, n_vars, lb, ub, options);

% --- 提取并展示最优结果 ---
best_xs = best_params(1);
best_ys = best_params(2);
best_Q = best_params(3);
best_sigma = best_params(4);
best_C_bg = best_params(5);

fprintf('\n--- 优化完成：C区污染源径向扩散模型反演结果 ---\n');
fprintf('最小平方和误差 (SSE): %.2f\n', min_sse);
fprintf('反演的污染源中心 (x, y): (%.1f, %.1f)\n', best_xs, best_ys);
fprintf('反演的峰值浓度 (Q): %.2f μg/g (高出背景值)\n', best_Q);
fprintf('反演的展布参数 (Sigma): %.1f m\n', best_sigma);
fprintf('反演的局部背景浓度 (C_bg): %.2f μg/g\n', best_C_bg);

%% 5. 结果可视化
disp('正在生成结果可视化图...');

figure('Name', 'C区污染源径向扩散模型溯源分析', 'Position', [100 100 1000 800]);
hold on;
grid on;
box on;

% --- 绘制背景: 预测的污染浓度场 ---
[grid_x, grid_y] = meshgrid(linspace(x_range_C(1), x_range_C(2), 100), ...
                            linspace(y_range_C(1), y_range_C(2), 100));
grid_points = [grid_x(:), grid_y(:)];
predicted_conc_grid = radial_diffusion_model(best_params, grid_points);
predicted_conc_grid(predicted_conc_grid < 0) = 0;

contourf(grid_x, grid_y, reshape(predicted_conc_grid, size(grid_x)), 20, 'LineStyle', 'none');
h_cb = colorbar;
ylabel(h_cb, '模型预测的Cr浓度 (μg/g)');
caxis([0, max(obs_Cr_conc) * 1.1]);

% --- 绘制观测点 (颜色代表观测浓度) ---
scatter(obs_points(:,1), obs_points(:,2), 100, obs_Cr_conc, 'filled', 'MarkerEdgeColor', 'k');

% --- 绘制反演的污染源中心 ---
plot(best_xs, best_ys, 'p', 'MarkerSize', 20, 'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'k', 'LineWidth', 2);

% --- 图例和标签 ---
% **注意：这里不再有风向箭头**
legend({'', '观测采样点 (颜色代表Cr浓度)', '反演的污染源中心'}, ...
        'Location', 'northwest', 'FontSize', 12);
title('C区(东南部山区)Cr污染源径向扩散模型反演', 'FontSize', 16, 'FontWeight', 'bold');
xlabel('X 坐标 (m)', 'FontSize', 12);
ylabel('Y 坐标 (m)', 'FontSize', 12);
axis(horzcat(x_range_C, y_range_C));
hold off;


%% ========================================================================
%                         辅助函数
% ========================================================================

function sse = calculate_sse_radial(params, obs_points, obs_conc)
    % 使用径向模型计算预测浓度
    predicted_conc = radial_diffusion_model(params, obs_points);
    
    % 确保预测浓度不为负
    predicted_conc(predicted_conc < 0) = 0;
    
    % 计算平方和误差
    sse = sum((predicted_conc - obs_conc).^2);
end

function C = radial_diffusion_model(params, target_points)
    % 径向高斯扩散模型
    % Inputs:
    %   params:        1x5向量 [xs, ys, Q, sigma, C_bg]
    %   target_points: N x 2 矩阵，[x, y] 坐标
    % Output:
    %   C:             N x 1 向量，各目标点的预测浓度

    % 从参数向量中解包参数
    xs = params(1);
    ys = params(2);
    Q = params(3);
    sigma = params(4);
    C_bg = params(5);
    
    % 计算每个目标点到源中心的距离 r
    r_sq = (target_points(:,1) - xs).^2 + (target_points(:,2) - ys).^2;
    
    % 计算模型预测浓度
    % C(r) = Q * exp(-r^2 / (2*sigma^2)) + C_bg
    C = Q * exp(-r_sq / (2 * sigma^2)) + C_bg;
    
    % 处理任何可能出现的NaN或Inf值
    C(isnan(C) | isinf(C)) = C_bg; % 如果出现计算错误，赋值为背景值
end