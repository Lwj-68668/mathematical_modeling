clear; clc; close all;
clear clc;


%% --------------------- 检查并设置GPU ---------------------
useGPU = false;
try
    
    d = gpuDevice;
    use
    if d.DeviceSupported
        useGPU = true;
        disp(['GPU detected: ' d.Name '. Running simulation on GPU.']);
        cast = @(x) gpuArray(x);
    else
        disp('GPU detected, but not supported. Running on CPU.');
        cast = @(x) x;
    end
catch
    disp('No compatible GPU found or Parallel Computing Toolbox is not available. Running on CPU.');
    cast = @(x) x;
end

%% --------------------- 仿真参数 ---------------------
Nx = 1000;
Ny_vis = 1000;
y_buffer_factor = 2; 
Ny_sim = round(Ny_vis * y_buffer_factor);
fprintf('Visualization domain Y-size (Ny_vis): %d\n', Ny_vis);
fprintf('Simulation domain Y-size (Ny_sim): %d\n', Ny_sim);


printf('S')


Lx = 10000e-9;
Ly_vis = 10000e-9;
dx = Lx / Nx;
dy = Ly_vis / Ny_vis;
Ly_sim = Ny_sim * dy;

c0 = 3e8;
dt = 0.99 / (c0 * sqrt(1/dx^2 + 1/dy^2));
%% 
eps0 = 8.854e-12;
mu0  = 4*pi*1e-7;
eps = cast(eps0 * ones(Nx, Ny_sim));
mu  = cast(mu0  * ones(Nx, Ny_sim));

n_dielectric = 1.7;
eps_dielectric = n_dielectric^2 * eps0;

% --- 定义等腰直角三角柱 ---
centerX = Nx / 2 + 100; 
centerY = Ny_sim / 2;
triangle_height_pts = 250; 

v1_x = centerX - triangle_height_pts;
v1_y = centerY;
v2_x = centerX;
v2_y = centerY + triangle_height_pts;
v3_x = centerX;
v3_y = centerY - triangle_height_pts;

triangle_vertices_x_grid = [v1_x, v2_x, v3_x];
triangle_vertices_y_grid = [v1_y, v2_y, v3_y];

[Y_grid_cpu, X_grid_cpu] = meshgrid(1:Ny_sim, 1:Nx);

triangle_mask = inpolygon(X_grid_cpu, Y_grid_cpu, triangle_vertices_x_grid, triangle_vertices_y_grid);
eps(triangle_mask) = eps_dielectric;
% ---------------------------------------------------

nSteps = 4500; 
f0 = 200e12; 
omega = 2*pi*f0;
t0 = 100;    
spread = 30;

%% --------------------- 初始化 ---------------------
Ez = cast(zeros(Nx, Ny_sim));
Hx = cast(zeros(Nx, Ny_sim));
Hy = cast(zeros(Nx, Ny_sim));

Ez_left_old  = cast(zeros(1, Ny_sim));
Ez_right_old = cast(zeros(1, Ny_sim));
Ez_top_old   = cast(zeros(Nx, 1));
Ez_bot_old   = cast(zeros(Nx, 1));

Ez_fft = cast(complex(zeros(Nx, Ny_sim))); 

Ez_clim_max = 1.2;

hFig = figure('Position',[100 100 700 800]); 

%% --------------------- 主循环 ---------------------
disp('Starting FDTD simulation...');
tic;

for n = 1:nSteps
    Hx(:,1:end-1) = Hx(:,1:end-1) - (dt./mu(:,1:end-1)) .* ( (Ez(:,2:end) - Ez(:,1:end-1)) / dy );
    Hy(1:end-1,:) = Hy(1:end-1,:) + (dt./mu(1:end-1,:)) .* ( (Ez(2:end,:) - Ez(1:end-1,:)) / dx );
    
    Ez(2:end-1,2:end-1) = Ez(2:end-1,2:end-1) + (dt./eps(2:end-1,2:end-1)) .* ( ...
          (Hy(2:end-1,2:end-1) - Hy(1:end-2,2:end-1)) / dx ...
        - (Hx(2:end-1,2:end-1) - Hx(2:end-1,1:end-2)) / dy );
    
    source_term = exp(-((n - t0)/spread)^2) .* cos(omega * n * dt);
    Ez(20, :) = Ez(20, :) + source_term;
    
    % ABC 边界条件
    Ez(1,:) = Ez_left_old + ((c0*dt - dx)/(c0*dt + dx)) .* (Ez(2,:) - Ez(1,:));
    Ez_left_old = Ez(2,:);
    Ez(Nx,:) = Ez_right_old + ((c0*dt - dx)/(c0*dt + dx)) .* (Ez(Nx-1,:) - Ez(Nx,:));
    Ez_right_old = Ez(Nx-1,:);
    Ez(:,1) = Ez_bot_old + ((c0*dt - dy)/(c0*dt + dy)) .* (Ez(:,2) - Ez(:,1));
    Ez_bot_old = Ez(:,2);
    Ez(:,Ny_sim) = Ez_top_old + ((c0*dt - dy)/(c0*dt + dy)) .* (Ez(:,Ny_sim-1) - Ez(:,Ny_sim));
    Ez_top_old = Ez(:,Ny_sim-1);
    
    Ez_fft = Ez_fft + Ez * exp(-1j * omega * n * dt);

    if mod(n, 100) == 0 
        y_vis_start = floor(centerY - Ny_vis/2) + 1;
        y_vis_end = y_vis_start + Ny_vis - 1;
        Ez_to_plot = gather(Ez(:, y_vis_start:y_vis_end));

        imagesc(Ez_to_plot.');
        axis equal tight;
        colormap(bwr(256));
        clim([-Ez_clim_max, Ez_clim_max]);
        colorbar;
        
        y_coords_vis = triangle_vertices_y_grid - y_vis_start + 1;
        hold on;
        plot([triangle_vertices_x_grid, triangle_vertices_x_grid(1)], ...
             [y_coords_vis, y_coords_vis(1)], ...
             'w--', 'LineWidth', 1.5);
        hold off;
        
        title(sprintf('瞬时 Ez 场 (时间步 %d / %d)', n, nSteps));
        xlabel('x 网格点'); ylabel('y 网格点 (可视化区域)');
        drawnow;
    end
end

if useGPU
    wait(gpuDevice);
end
elapsed_time = toc;
fprintf('Simulation finished. Total time: %.2f seconds.\n', elapsed_time);

%% ----- 计算并绘制光强分布 (采用代码B的归一化和色彩风格) -----
disp('Calculating and plotting final intensity distribution with new style...');

Ez_fft_cpu = gather(Ez_fft);
Intensity = abs(Ez_fft_cpu).^2;

% --- 归一化处理 (类似代码 B 的风格) ---
% 为了归一化，我们需要一个参考的入射光强 |E_inc|^2。
% 我们在棱镜前，远离源和边界的一个区域内计算平均光强作为参考值 I0。
% 源在 x=20, 棱镜顶点在 x=350。选择 x=[200, 300] 作为参考区域是安全的。
ref_x_start = 200;
ref_x_end = 300;
% 在y方向的中心区域取样
ref_y_center_span = 200;
ref_y_start = floor(Ny_sim/2 - ref_y_center_span/2);
ref_y_end = floor(Ny_sim/2 + ref_y_center_span/2);

% 计算参考光强 I0 (即入射光强 |E_inc|^2)
I0 = mean(Intensity(ref_x_start:ref_x_end, ref_y_start:ref_y_end), 'all');
if I0 == 0
    warning('Reference intensity is zero. Normalization might fail. Using 1 instead.');
    I0 = 1;
end

% 计算归一化光强
Intensity_normalized = Intensity / I0;

% 提取用于可视化的区域数据
y_vis_start = floor(centerY - Ny_vis/2) + 1;
y_vis_end = y_vis_start + Ny_vis - 1;
Intensity_to_plot = Intensity_normalized(:, y_vis_start:y_vis_end);

% --- 绘图 (类似代码 B 的风格) ---
figure('Position', [200 200 700 700]);
imagesc((1:Nx)*dx*1e6, (1:Ny_vis)*dy*1e6, Intensity_to_plot.'); 
axis equal tight;
shading interp; % 使图像更平滑，类似于 pcolor 的效果

% 使用 'jet' colormap
colormap('jet'); 
h_bar = colorbar;
ylabel(h_bar, '归一化光强 |E_z|^2 / |E_{inc}|^2');

% 设置颜色映射范围 (clim)，以突出细节
% 忽略最高的0.2%的点 (即取99.8%分位数)，防止极端峰值压缩色条的动态范围
max_intensity_display = quantile(Intensity_to_plot(:), 0.998); 
clim([0, max_intensity_display]);

% 标题和轴标签
xlabel('X (\mum)');
ylabel('Y (\mum)');
title(sprintf('光子纳米射流光强分布 (f = %.1f THz, n = %.1f)', f0/1e12, n_dielectric));

hold on;
% 在物理坐标中绘制三角形轮廓
triangle_vertices_x_um = triangle_vertices_x_grid * dx * 1e6;
% 将y的网格坐标转换为绘图区域的物理坐标
y_coords_vis_relative = triangle_vertices_y_grid - y_vis_start + 1;
triangle_vertices_y_um = y_coords_vis_relative * dy * 1e6;
plot([triangle_vertices_x_um, triangle_vertices_x_um(1)], ...
     [triangle_vertices_y_um, triangle_vertices_y_um(1)], ...
     'w--', 'LineWidth', 1.5);
hold off;

disp('Final intensity plot generated.');


% --- 原始的 bwr colormap (用于瞬时场) ---
function cmap = bwr(n)
    if nargin < 1
        n = 256;
    end
    c = [0 0 1; 1 1 1; 1 0 0]; % Blue-White-Red
    idx = linspace(0, 1, n);
    cmap = interp1(linspace(0, 1, size(c, 1)), c, idx);
end