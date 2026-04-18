%% bench_dragon_result1.m
% 计算“板凳龙”在阿基米德螺线上的把手位置与速度，并按论文表格写入 result1.xlsx
% Author: ChatGPT
clear; clc;

%% 常量与参数（全部 SI 制）
p  = 0.55;                 % 螺距 (m)
b  = p/(2*pi);             % r = b*theta (m/rad)
v  = 1.0;                  % 龙头前把手切向速度 (m/s)
N_board   = 223;           % 板凳总数
N_handle  = N_board + 1;   % 把手中心的个数(含最前与最后)
t_list    = 0:1:300;       % 每秒一个时刻
Nt        = numel(t_list);

% 同一块板上两孔中心距（用于相邻把手之间的弦长约束）
d = zeros(N_board,1);
d(1)           = 3.41 - 0.55;   % 龙头：L1-0.55=2.86 m
d(2:N_board)   = 2.20 - 0.55;   % 龙身/尾：2.20-0.55=1.65 m

% 初始：龙头角度（第16圈 A 点，取A点角度为0）
theta1_0 = 32*pi;

% 预分配
theta  = zeros(N_handle, Nt);
dtheta = zeros(N_handle, Nt);
x      = zeros(N_handle, Nt);
y      = zeros(N_handle, Nt);
vx     = zeros(N_handle, Nt);
vy     = zeros(N_handle, Nt);
spd    = zeros(N_handle, Nt);

% --------- 一些内联函数 -------------
U       = @(th) th.*sqrt(1+th.^2) + asinh(th);             % 弧长的无量纲函数
Uprime  = @(th) 2*sqrt(1+th.^2);
S_from_theta = @(th) (b/2).*U(th);                          % 弧长 S(θ)
theta_head_by_t = @(t,th0) invU( U(th0) - (2*v/b)*t, th0 ); % 牛顿反求 θ1(t)

% 坐标与速度（给定 θ 与 dθ/dt）
xy_from_theta  = @(th) deal(b*th.*cos(th), b*th.*sin(th));
v_from_theta   = @(th,dth) deal( ...
    b*dth.*(cos(th)-th.*sin(th)), ...
    b*dth.*(sin(th)+th.*cos(th)) );

%% t = 0：先放置所有把手在螺线上（全部在螺线上且满足弦长约束）
theta(1,1) = theta1_0;
for i = 1:N_board
    % 由已知 theta(i,1)，解出 theta(i+1,1)
    th_prev = theta(i,1);
    di      = d(i);
    % 初值：把局部当圆，φ0 ≈ θ + d/(b*θ)
    phi0    = th_prev + di/(b*max(th_prev,1e-6));
    theta(i+1,1) = solve_next_theta(th_prev, di, phi0, b);
end

% 角速度与速度向量
dtheta(1,1) = - v / ( b*sqrt(1 + theta(1,1)^2) );
for i = 1:N_board
    [A,B] = partials(theta(i,1), theta(i+1,1), b);
    dtheta(i+1,1) = - (A/B) * dtheta(i,1);
end
[x(:,1), y(:,1)] = xy_from_theta(theta(:,1));
[vx(:,1), vy(:,1)] = v_from_theta(theta(:,1), dtheta(:,1));
spd(:,1) = hypot(vx(:,1), vy(:,1));

%% 其余时刻
for k = 2:Nt
    t  = t_list(k);
    % 龙头：由弧长方程反求 θ1(t) —— 用上一步的线性预测做初值
    th1_pred = theta(1,k-1) - 1 * v/(b*sqrt(1 + theta(1,k-1)^2));
    theta(1,k) = theta_head_by_t(t, theta1_0);
    if ~isfinite(theta(1,k)), theta(1,k) = th1_pred; end

    % 逐节弦长约束求解所有把手角度
    for i = 1:N_board
        th_prev = theta(i,k);
        di      = d(i);
        % 预测初值：用上一时刻的同一个把手角度/或圆近似，取较大者确保单调
        phi0    = max(theta(i+1,k-1), th_prev + di/(b*max(th_prev,1e-6)));
        theta(i+1,k) = solve_next_theta(th_prev, di, phi0, b);
    end

    % 链式导数（角速度）
    dtheta(1,k) = - v / ( b*sqrt(1 + theta(1,k)^2) );
    for i = 1:N_board
        [A,B] = partials(theta(i,k), theta(i+1,k), b);
        dtheta(i+1,k) = - (A/B) * dtheta(i,k);
    end

    % 直角坐标与速度向量
    [x(:,k), y(:,k)]       = xy_from_theta(theta(:,k));
    [vx(:,k), vy(:,k)]     = v_from_theta(theta(:,k), dtheta(:,k));
    spd(:,k)               = hypot(vx(:,k), vy(:,k));
end

%% === 生成“论文表格”两张工作表 ===
filename = 'result1.xlsx';
if exist(filename,'file'), delete(filename); end

% 需要输出的时刻索引
cols_t = [0 60 120 180 240 300] + 1;   % +1 因为 t=0 对应第1列
time_headers = {'0 s','60 s','120 s','180 s','240 s','300 s'};

% 行选择：龙头、身(1/51/101/151/201)、龙尾(后)
idx_head = 1;
idx_body = @(k) 1 + k;   % 第k节龙身的“前把手”在把手索引=1+k
rows_sel = [idx_head,  idx_body(1),  idx_body(51), idx_body(101), ...
            idx_body(151), idx_body(201), N_handle];

% ---- 表1：位置 ----
row_names_pos = { ...
  '龙头 x (m)'; '龙头 y (m)'; ...
  '第1节龙身 x (m)';   '第1节龙身 y (m)'; ...
  '第51节龙身 x (m)';  '第51节龙身 y (m)'; ...
  '第101节龙身 x (m)'; '第101节龙身 y (m)'; ...
  '第151节龙身 x (m)'; '第151节龙身 y (m)'; ...
  '第201节龙身 x (m)'; '第201节龙身 y (m)'; ...
  '龙尾（后） x (m)';  '龙尾（后） y (m)'; };

C1 = cell(1 + numel(row_names_pos), 1 + numel(cols_t));
C1(1,2:end) = time_headers;
C1(2:end,1) = row_names_pos;

% 依次填入对应行
rr = 2;
for krow = 1:numel(rows_sel)-1
    id = rows_sel(krow);
    C1(rr    ,2:end) = num2cell(round(x(id,cols_t), 6));
    C1(rr + 1,2:end) = num2cell(round(y(id,cols_t), 6));
    rr = rr + 2;
end
% 龙尾（后）
id_tail = rows_sel(end);
C1(end-1,2:end) = num2cell(round(x(id_tail,cols_t), 6));
C1(end  ,2:end) = num2cell(round(y(id_tail,cols_t), 6));

writecell(C1, filename, 'Sheet','表1 位置','Range','A1');

% ---- 表2：速度大小 ----
row_names_spd = { ...
  '龙头 (m/s)'; '第1节龙身 (m/s)'; '第51节龙身 (m/s)'; ...
  '第101节龙身 (m/s)'; '第151节龙身 (m/s)'; ...
  '第201节龙身 (m/s)'; '龙尾（后） (m/s)'};

C2 = cell(1 + numel(row_names_spd), 1 + numel(cols_t));
C2(1,2:end) = time_headers;
C2(2:end,1) = row_names_spd;

vals = [ idx_head, idx_body(1), idx_body(51), idx_body(101), ...
         idx_body(151), idx_body(201), N_handle ];
for r = 1:numel(vals)
    C2(1+r, 2:end) = num2cell(round(spd(vals(r), cols_t), 6));
end
writecell(C2, filename, 'Sheet','表2 速度','Range','A1');

fprintf('已写入 %s ：工作表《表1 位置》《表2 速度》。\n', filename);

%% ================== 局部函数 ==================
function th = invU(W, th0)
    % 解 U(th) = W 的牛顿法；U'(th) = 2*sqrt(1+th^2)
    % 提供鲁棒性：若步长越界则回退
    Ufun  = @(t) t.*sqrt(1+t.^2) + asinh(t);
    Upfun = @(t) 2*sqrt(1+t.^2);
    th = th0;
    for it = 1:40
        F  = Ufun(th) - W;
        dF = Upfun(th);
        step = - F/dF;
        th_new = th + step;
        % 保守回退：若没有改进则缩步
        if ~isfinite(th_new)
            step = step/2; th_new = th + step;
        end
        if abs(Ufun(th_new)-W) > abs(F)
            th_new = th + 0.5*step;
        end
        th = th_new;
        if abs(F) < 1e-13, break; end
    end
end

function phi = solve_next_theta(theta_prev, di, phi0, b)
    % 解：||r(theta_prev)-r(phi)|| = di，r=b*theta*(cos, sin)
    % 带保护的牛顿迭代（夹逼区间在 (theta_prev, theta_prev + 2d/(b*theta_prev))）
    th  = theta_prev;
    lb  = th + 1e-12;
    ub  = th + 2*di/(b*max(th,1e-6));
    phi = min(max(phi0, lb), ub);

    for it = 1:60
        F  = chordF(th, phi, b) - di^2;
        dF = dF_dphi(th, phi, b);
        step = - F / dF;
        phi_new = phi + step;
        % 保证落在 (lb, ub) 内；若不在就折半
        while (phi_new <= lb) || (phi_new >= ub) || ~isfinite(phi_new)
            step = step/2; phi_new = phi + step;
            if abs(step) < 1e-14, break; end
        end
        % 若没有改进亦折半
        if abs(chordF(th, phi_new, b) - di^2) > abs(F)
            phi_new = (phi + phi_new)/2;
        end
        if abs(phi_new - phi) < 1e-13
            phi = phi_new; break;
        end
        phi = phi_new;
    end
end

function val = chordF(th, ph, b)
    % 距离平方：b^2*(th^2 + ph^2 - 2*th*ph*cos(th-ph))
    dlt = th - ph;
    val = b^2*(th^2 + ph^2 - 2*th*ph*cos(dlt));
end

function dFdphi = dF_dphi(th, ph, b)
    % 对 phi 的偏导
    dlt = th - ph;
    dFdphi = 2*b^2*( ph - th*cos(dlt) - th*ph*sin(dlt) );
end

function [dFdth, dFdphi] = partials(th, ph, b)
    % F(th,ph)=b^2*(th^2+ph^2 - 2*th*ph*cos(th-ph)) - d^2
    dlt = th - ph;
    dFdth  = 2*b^2*( th - ph*cos(dlt) + th*ph*sin(dlt) );
    dFdphi = 2*b^2*( ph - th*cos(dlt) - th*ph*sin(dlt) );
end
