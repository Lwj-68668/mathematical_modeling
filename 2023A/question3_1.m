%% bench_dragon_Q3_minpitch.m
% 求解第3问：在掉头圆半径 4.5 m 下，使龙头沿螺线盘入到边界且全程无非相邻板凳碰撞的最小螺距 p_min
% 说明：
%  - 完整几何：所有把手在同一阿基米德螺线 r=b*theta 上，逐节牛顿解弦长约束
%  - 碰撞判定：板凳近似为矩形（主轴 = 把手连线），用分离轴定理(SAT)检测重叠/接触
%  - 路径扫描：从 theta1(0)=32*pi (第16圈) 盘入到 r=4.5 m 的全过程，按弧长等步检查
%  - 搜索：对 p 做二分搜索，返回最小可行 p_min
%
% 建议 MATLAB R2019a+；若电脑较慢，可减小 N_STEPS 或放宽 tol_p

clear; clc;

%% ================== 常量与参数（SI） ==================
R_TURN = 4.5;      % 掉头半径 (m) —— 直径9 m
w      = 0.30;     % 板凳宽 (m)
e      = 0.275;    % 孔中心到最近板端 (m)
L1     = 3.41;     % 龙头板长 (m)
Lx     = 2.20;     % 龙身/尾板长 (m)
N_board  = 223;    % 板凳总数
N_handle = N_board + 1;

% 同板两孔中心距（刚性约束）
d = zeros(N_board,1);
d(1)           = L1 - 2*e;        % 2.86 m
d(2:N_board)   = Lx - 2*e;        % 1.65 m

% 初始龙头角：第16圈A点（把A点参考角取0）
theta1_0 = 32*pi;

% 扫描步数（沿弧长等步）；可调：越大越严谨、越慢
N_STEPS  = 200;

% 二分搜索参数
p_lo  = 0.35;        % 下界（倾向不可行）
p_hi  = 0.55;        % 上界（倾向可行）
tol_p = 5e-4;        % 螺距容差（m）

% 数值容差
SEP_TOL = 1e-9;      % SAT 分离轴判据的分离裕度
MAX_IT_NEWTON = 80;  % 牛顿迭代上限

%% ============ 打印一个解析“保守保证”下界 (箭矢近似) 供参考 ============
sag = @(dlen,r) (dlen.^2)./(8*r);
p_safe_analytic = w + sag(d(1), R_TURN) + sag(d(2), R_TURN);
fprintf('解析保守下界（箭矢近似）：p_safe ≈ %.4f m\n', p_safe_analytic);

%% ======================= 主计算：二分搜索 p_min ==========================
tic;
% 先确保形成“下界不可行、上界可行”的括区
while scan_feasible_along_path(p_lo, N_STEPS, theta1_0, R_TURN, d, L1, Lx, w, e, SEP_TOL, MAX_IT_NEWTON)
    p_lo = p_lo - 0.02;
    if p_lo <= 0.20, break; end
end
while ~scan_feasible_along_path(p_hi, N_STEPS, theta1_0, R_TURN, d, L1, Lx, w, e, SEP_TOL, MAX_IT_NEWTON)
    p_hi = p_hi + 0.02;
    if p_hi >= 1.20, break; end
end

% 二分
iter = 0;
while (p_hi - p_lo) > tol_p && iter < 30
    pm = 0.5*(p_lo + p_hi);
    ok = scan_feasible_along_path(pm, N_STEPS, theta1_0, R_TURN, d, L1, Lx, w, e, SEP_TOL, MAX_IT_NEWTON);
    if ok
        p_hi = pm;
    else
        p_lo = pm;
    end
    iter = iter + 1;
    fprintf('[Iter %2d] pm=%.6f -> %s\n', iter, pm, tern(ok,'OK','COLLIDE'));
end
p_min = p_hi;
toc;

fprintf('\n================ 结果 ================\n');
fprintf('最小可行螺距 p_min ≈ %.6f m\n', p_min);
fprintf('工程可取 p = %.3f m\n', round(p_min,3));
fprintf('（对比解析保守下界 p_safe ≈ %.4f m）\n', p_safe_analytic);

%% （可选）在 p_min 处绘制“到达掉头边界时刻”的位形，便于论文展示
DO_PLOT = true;
if DO_PLOT
    b = p_min/(2*pi);
    theta1_end = R_TURN / b;
    thetas = chain_thetas_at_theta1(theta1_end, b, d, MAX_IT_NEWTON);
    geoms  = bench_geoms(thetas, b, L1, Lx, w, e);

    figure('Name','Q3: 终止位形（到达掉头边界）','Color','w'); hold on; axis equal; grid on;
    % 画参考螺线
    th_vis = linspace(0, max(thetas)+pi, 2000);
    r_vis  = b*th_vis;
    plot(r_vis.*cos(th_vis), r_vis.*sin(th_vis), 'k--', 'LineWidth', 1.0);

    % 画掉头圆
    th = linspace(0,2*pi,400);
    plot(R_TURN*cos(th), R_TURN*sin(th), 'b-', 'LineWidth', 1.2);

    % 画每块板凳
    for i=1:N_board
        draw_bench(geoms{i}, (i==1), (i==N_board));
    end
    title(sprintf('p_{min}≈%.4f m,  \\theta_1^*=%.3f rad,  R_{turn}=%.1f m', p_min, theta1_end, R_TURN));
    xlabel('x (m)'); ylabel('y (m)');
end

%% =========================== 工具函数区 ===========================
function out = tern(tf, a, b); if tf, out=a; else, out=b; end; end

function ok = scan_feasible_along_path(p, N_steps, theta1_0, R_TURN, d, L1, Lx, w, e, SEP_TOL, MAX_IT_NEWTON)
% 沿路径（按弧长等步）扫描从 theta1_0 到 theta1_end = R_TURN/b，逐步检测碰撞
    b = p/(2*pi);
    theta_start = theta1_0;
    theta_end   = R_TURN / b;

    [U0,~] = U_of_theta(theta_start);
    [U1,~] = U_of_theta(theta_end);

    th = theta_start;
    ok = true;
    for k = 1:N_steps
        Uk = U0 + (U1-U0)*k/N_steps;
        th = theta_from_U(Uk, th);                  % 用上一步作初值，快速稳定
        thetas = chain_thetas_at_theta1(th, b, d, MAX_IT_NEWTON);
        geoms  = bench_geoms(thetas, b, L1, Lx, w, e);
        if any_collision(geoms, SEP_TOL)
            ok = false; return;
        end
    end
end

function [U, Up] = U_of_theta(theta)
% U(theta) = theta*sqrt(1+theta^2) + asinh(theta)
% S = (b/2)*(U(theta_hi)-U(theta_lo))
    s  = sqrt(1 + theta.^2);
    U  = theta.*s + asinh(theta);
    Up = 2*s;
end

function theta = theta_from_U(Utar, theta_init)
% 反解 U(theta)=Utar 的牛顿法
    theta = theta_init;
    for it=1:50
        [Uval, Up] = U_of_theta(theta);
        f = Uval - Utar;
        if abs(f) < 1e-12, break; end
        theta = theta - f / Up;
    end
end

function thetas = chain_thetas_at_theta1(theta1, b, d, MAX_IT_NEWTON)
% 已知龙头角 theta1，逐节解出整个链条的把手角 thetas(1..224)
    N_board = numel(d);
    thetas  = zeros(N_board+1,1);
    thetas(1) = theta1;
    for i = 1:N_board
        thetas(i+1) = solve_next_theta(thetas(i), d(i), b, MAX_IT_NEWTON);
    end
end

function phi = solve_next_theta(theta_prev, di, b, MAX_IT_NEWTON)
% 解 phi>theta_prev: ||r(phi)-r(theta_prev)|| = di
    th = theta_prev;
    lb = th + 1e-14;
    ub = th + 2*di/(b*max(th,1e-9));     % 小圆近似上界
    phi = min(max(th + di/(b*max(th,1e-9)), lb), ub);   % 初值

    for it=1:MAX_IT_NEWTON
        F  = chordF(th, phi, b) - di^2;
        if abs(F) < 1e-14, break; end
        dF = dF_dphi(th, phi, b);
        step = -F / dF;
        phi_new = phi + step;
        tries = 0;
        while (phi_new <= lb || phi_new >= ub) && tries<20
            step = step/2; phi_new = phi + step; tries=tries+1;
        end
        if abs(chordF(th, phi_new, b) - di^2) > abs(F)
            phi_new = 0.5*(phi + phi_new);
        end
        if abs(phi_new - phi) < 1e-13, phi=phi_new; break; end
        phi = phi_new;
    end
end

function val = chordF(th, ph, b)
    dlt = th - ph;
    val = b^2*(th^2 + ph^2 - 2*th*ph*cos(dlt));
end

function dFdphi = dF_dphi(th, ph, b)
    dlt = th - ph;
    dFdphi = 2*b^2*( ph - th*cos(dlt) - th*ph*sin(dlt) );
end

function geoms = bench_geoms(thetas, b, L1, Lx, w, e)
% 返回每节板凳的矩形几何（中心 c，主轴 u，法向 n，半长 hl，半宽 hw）
    N_board = numel(thetas)-1;
    geoms = cell(N_board,1);
    for i=1:N_board
        th_i   = thetas(i);
        th_ip1 = thetas(i+1);
        ri = b*th_i;   rj = b*th_ip1;
        xi = ri*cos(th_i); yi = ri*sin(th_i);
        xj = rj*cos(th_ip1); yj = rj*sin(th_ip1);
        dxy = [xj - xi; yj - yi];
        D = hypot(dxy(1), dxy(2));
        u = dxy / D;  n = [0 -1; 1 0]*u;
        Li = (i==1)*L1 + (i>1)*Lx;
        fpt = [xi; yi] - e*u;   % 前端
        rpt = [xj; yj] + e*u;   % 后端
        c   = 0.5*(fpt + rpt);  % 中心
        geom.c = c;
        geom.u = u;
        geom.n = n;
        geom.hl = 0.5*Li;
        geom.hw = 0.5*w;
        geoms{i} = geom;
    end
end

function sep = sep_on_axis(gi, gj, a)
% 在轴 a 上的“分离度”：>0 表示分离；<=0 表示接触/重叠
    a = a / norm(a);
    dc = gj.c - gi.c;
    sep = abs(dot(a, dc)) - hproj(gi, a) - hproj(gj, a);
end

function hp = hproj(g, a)
% 矩形在轴 a 上的半投影长度
    hp = g.hl*abs(dot(a, g.u)) + g.hw*abs(dot(a, g.n));
end

function tf = rects_overlap(gi, gj, SEP_TOL)
% SAT：若所有候选轴的 sep <= 0(+tol) 则重叠/接触
    axes = [gi.u, gi.n, gj.u, gj.n];
    for k=1:4
        if sep_on_axis(gi, gj, axes(:,k)) > SEP_TOL
            tf = false; return;
        end
    end
    tf = true;
end

function tf = any_collision(geoms, SEP_TOL)
% 只检查非相邻板凳（|i-j|>=2）；配合一个快速半径差预筛
    N = numel(geoms);
    rs = zeros(N,1);
    for i=1:N
        rs(i) = norm(geoms{i}.c);
    end
    RAD_BAND = 0.5*(3.41 + 2.20) + 0.30;  % 粗略带宽：半长之和+宽，减少远距对
    for i=1:N
        for j=i+2:N
            if abs(rs(i) - rs(j)) > RAD_BAND
                continue;
            end
            if rects_overlap(geoms{i}, geoms{j}, SEP_TOL)
                tf = true; return;
            end
        end
    end
    tf = false;
end

function draw_bench(g, isHead, isTail)
% 简单画四顶点
    u = g.u; n = g.n; c = g.c;
    p1 = c + g.hl*u + g.hw*n;
    p2 = c + g.hl*u - g.hw*n;
    p3 = c - g.hl*u - g.hw*n;
    p4 = c - g.hl*u + g.hw*n;
    P  = [p1 p2 p3 p4];
    if isHead
        fc = [1 0.4 0.4];
    elseif isTail
        fc = [0.4 0.6 1.0];
    else
        fc = [0.8 0.8 0.8];
    end
    patch(P(1,:), P(2,:), fc, 'EdgeColor','k', 'LineWidth', 0.7, 'FaceAlpha', 0.9);
end
