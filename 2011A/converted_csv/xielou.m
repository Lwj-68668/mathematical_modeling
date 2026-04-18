% --- 模型三：中下部Hg泄露/运输污染源 ---
clear; clc; close all;

% 1. 准备数据
[data, grid_x, grid_y, grid_altitude] = prepare_data();

% 2. 确定污染源位置 (点#182(13694, 2357), #185(14896, 1603) 在此区域)
source_coord = [mean([13694, 14896]), mean([2357, 1603])];

% 3. 定义模型参数 (主要针对Hg)
Q_wind = 0.05;      % 泄露事件，风力影响极小 (除非是高挥发性)
Q_water = 0.8;      % 径流冲刷是重要途径
Q_diffusion = 1.0;  % 土地扩散是主要方式

% 风力模型参数 (地面源)
u = 4.0;
H = 1;              % 地面泄露，高度几乎为0
theta_wind = 45;

% 水流模型参数
D_r = 800; % 衰减快

% 扩散模型参数
sigma_d = 700; % 泄露点污染范围集中

% 4. 在网格上计算各种贡献
[rows, cols] = size(grid_x);
C_wind = zeros(rows, cols);
C_water = zeros(rows, cols);
C_diffusion = zeros(rows, cols);

% 计算地形梯度
[grad_x, grad_y] = gradient(grid_altitude, mean(diff(grid_x(1,:))), mean(diff(grid_y(:,1))));
V_flow_norm = sqrt(grad_x.^2 + grad_y.^2);
V_flow_x = -grad_x ./ V_flow_norm; % 水流方向单位向量
V_flow_y = -grad_y ./ V_flow_norm;

% 变换到风向坐标系
dx = grid_x - source_coord(1);
dy = grid_y - source_coord(2);
theta_rad = deg2rad(theta_wind);
x_prime = dx * cos(theta_rad) + dy * sin(theta_rad);
y_prime = -dx * sin(theta_rad) + dy * cos(theta_rad);

for r = 1:rows
    for c = 1:cols
        % --- 计算风力贡献 ---
        if x_prime(r,c) > 0
            sigma_y = 0.16 * x_prime(r,c) * (1 + 0.0001 * x_prime(r,c))^-0.5;
            sigma_z = 0.14 * x_prime(r,c) * (1 + 0.0001 * x_prime(r,c))^-0.5;
            if sigma_y > 0 && sigma_z > 0
                C_wind(r,c) = (1 / (pi * u * sigma_y * sigma_z)) * ...
                              exp(-y_prime(r,c)^2 / (2*sigma_y^2)) * ...
                              exp(-H^2 / (2*sigma_z^2));
            end
        end

        % --- 计算土地扩散贡献 ---
        d = sqrt(dx(r,c)^2 + dy(r,c)^2);
        C_diffusion(r,c) = exp(-d^2 / (2*sigma_d^2));
        
        % --- 计算水源流动贡献 ---
        if d > 0
            V_sp_x = dx(r,c) / d;
            V_sp_y = dy(r,c) / d;
            cos_alpha = V_sp_x * V_flow_x(r,c) + V_sp_y * V_flow_y(r,c);
            C_water(r,c) = exp(-d / D_r) * max(0, cos_alpha);
        end
    end
end

% 归一化各贡献图，使其最大值为1
C_wind = C_wind / max(C_wind(:));
C_water = C_water / max(C_water(:));
C_diffusion = C_diffusion / max(C_diffusion(:));

% 最终总贡献
C_total = Q_wind * C_wind + Q_water * C_water + Q_diffusion * C_diffusion;


% 5. 可视化
figure('Name', '污染源1: 工业区模型', 'Position', [50, 50, 1600, 800]);

subplot(1,4,1);
pcolor(grid_x, grid_y, C_wind); shading interp; axis equal tight;
title('风力传播贡献 (主)'); colorbar; xlabel('X (m)'); ylabel('Y (m)');
hold on; plot(source_coord(1), source_coord(2), 'r*', 'MarkerSize', 10);

subplot(1,4,2);
pcolor(grid_x, grid_y, C_water); shading interp; axis equal tight;
title('水源流动贡献 (辅)'); colorbar;
hold on; plot(source_coord(1), source_coord(2), 'r*', 'MarkerSize', 10);

subplot(1,4,3);
pcolor(grid_x, grid_y, C_diffusion); shading interp; axis equal tight;
title('土地扩散贡献 (辅)'); colorbar;
hold on; plot(source_coord(1), source_coord(2), 'r*', 'MarkerSize', 10);

subplot(1,4,4);
pcolor(grid_x, grid_y, C_total); shading interp; axis equal tight;
title('综合污染贡献'); colorbar;
hold on;
plot(source_coord(1), source_coord(2), 'r*', 'MarkerSize', 10, 'LineWidth', 2);
contour(grid_x, grid_y, grid_altitude, 'k--'); % 叠加地形
scatter(data.x, data.y, 15, data.P_nemerow, 'filled'); % 叠加真实污染点
caxis([0, quantile(data.P_nemerow, 0.95)]); % 调整颜色范围