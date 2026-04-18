%% bench_dragon_Q3_turnaround.m
% 第3问：双向（顺时针盘入 & 逆时针盘出）且相位未知的“最小螺距”求解
% 方法：
%  1) 扫掠环带分离：内圈取“外侧包络”，外圈取“内侧包络”，若环带在任意极角上分离 ⇒ 任意相位安全
%  2) 单股盘入的“非相邻碰撞”校核（全链 + SAT） ⇒ 得到 p_min_oneway
%  3) 取 p_min = max(p_min_ring, p_min_oneway)
%
% 建议：MATLAB R2019a+；如需更严谨可加密角度采样与路径步数

clear; clc;

%% ============= 常量（SI） =============
R_TURN = 4.5;     % 掉头半径 (m) —— 直径9m
w      = 0.30;    % 板宽 (m)
e      = 0.275;   % 孔到最近板端 (m)
L1     = 3.41;    % 龙头板长 (m)
Lx     = 2.20;    % 龙身/尾 (m)
d_head = L1 - 2*e;   % 2.86 m
d_body = Lx - 2*e;   % 1.65 m
N_board  = 223;   % 总板数
N_handle = N_board+1;
theta1_0 = 32*pi; % 16圈 A 点

% 数值参数
ANG_SAMPLES   = 540;   % 环带法的极角采样数（越大越严）
ONEWAY_STEPS  = 160;   % 单股盘入沿程步数（越大越严）
TOL_P         = 5e-4;  % 螺距二分容差
SEP_TOL       = 1e-9;  % SAT 分离轴公差
MAXIT_NEWTON  = 80;    % 牛顿迭代上限

%% ============= 1) 扫掠环带分离法（对任意相位保守） =============
% 思路：对给定 p，设 b=p/(2π)；取一段围绕掉头半径的极角区间，逐角度 θ 计算：
%   - 内圈（盘入）取“外侧包络半径” Rout_in(θ; d_inner)
%   - 外圈（盘出，下一圈 θ+2π）取“内侧包络半径” Rin_out(θ+2π; d_outer)
%   若 ∀θ: Rin_out(θ+2π) - Rout_in(θ) >= 0 ⇒ 两条环带不相交 ⇒ 任意相位均安全
%   其中 d_outer 取较大弦长 d_head，d_inner 取较小弦长 d_body，得到最不利组合

% 快速求一个解析近似下界（箭矢近似，供参考对比）
sag = @(dlen, r) r - sqrt(r.^2 - (dlen/2).^2); % 精确箭矢公式
p_safe_ring_analytic = fzero(@(p) p - w - sag(d_head, R_TURN + p) - sag(d_body, R_TURN), 0.43);


fprintf('【环带法】解析近似门槛（箭矢）: p ≈ %.4f m（仅参考）\n', p_safe_ring_analytic);

% 用数值环带法（精确几何）做二分搜索
p_lo = 0.32;   % 宽松下界
p_hi = 0.70;   % 宽松上界

% ==========================[ 代码修正处 ]==========================
% 修正：确保传递给 bisect_pitch 的函数返回逻辑值 true/false
[p_min_ring, ~] = bisect_pitch(@(p) ring_gap_min(p, R_TURN, w, e, d_head, d_body, ANG_SAMPLES, MAXIT_NEWTON) >= 0, ...
                               p_lo, p_hi, TOL_P);
% =================================================================

fprintf('【环带法】数值几何门槛（任意相位安全）: p_min_ring ≈ %.6f m\n', p_min_ring);

%% ============= 2) 单股盘入非相邻碰撞校核（全链 + SAT） =============
% 二分搜索得到 p_min_oneway
p_lo = 0.35; p_hi = 0.55;
[p_min_oneway, ~] = bisect_pitch(@(p) oneway_is_feasible(p, theta1_0, R_TURN, ...
                                        w, e, L1, Lx, N_board, ONEWAY_STEPS, SEP_TOL, MAXIT_NEWTON), ...
                                 p_lo, p_hi, TOL_P);

fprintf('【单股】全链 + SAT 门槛: p_min_oneway ≈ %.6f m\n', p_min_oneway);

%% ============= 3) 取两者较大者 =============
p_min = max(p_min_ring, p_min_oneway);
fprintf('\n========== 结论 ==========\n');
fprintf('最小螺距 p_min ≈ %.6f m（取 max{环带法, 单股盘入}）\n', p_min);
fprintf('工程可取 p = %.3f m\n', ceil(p_min*1000)/1000); % 向上取整到毫米

%% ============= （可选）可视化环带分离 =============
DO_PLOT = true;
if DO_PLOT
    b = p_min/(2*pi);
    theta_end = R_TURN / b;
    th = linspace(theta_end - pi, theta_end + pi, ANG_SAMPLES).';
    [Rout_in, Rin_out] = ring_profiles(th, b, w, e, d_body, d_head, MAXIT_NEWTON);
    figure('Color','w', 'Name', 'Ring Separation Visualization'); hold on; grid on; box on;
    plot(th, Rout_in, 'r', 'LineWidth', 1.5);     % 内圈外侧包络
    plot(th, Rin_out, 'b', 'LineWidth', 1.5);% 外圈内侧包络
    yline(R_TURN,'k--','R_{turn}');
    xlabel('\theta (rad)'); ylabel('半径 r (m)');
    title(sprintf('环带分离可视化 (临界状态): p=%.4f m', p_min));
    legend('内圈外包络 R_{out,in}(\theta)','外圈内包络 R_{in,out}(\theta+2\pi)','R_{turn}','Location','best');
    set(gca, 'FontSize', 12);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                                函数区
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [p_star, hist] = bisect_pitch(isOK_fun, p_lo, p_hi, tol_p)
% 二分搜索：isOK_fun(p) 返回 true/false —— true 表示“已满足安全”
% 要求：在调用前保证存在区间 [p_lo, p_hi] 使 isOK 从 false 变 true（或脚本使用较宽泛边界）
    hist = [];
    % 扩边（若不满足括区）
    max_grow = 30;
    it=0;
    while ~isOK_fun(p_hi) && it<max_grow, p_hi = p_hi + 0.02; it=it+1; end
    if it==max_grow, error('无法找到可行的上界 p_hi'); end
    it=0;
    while isOK_fun(p_lo)  && it<max_grow, p_lo = p_lo - 0.02; it=it+1; end
    if it==max_grow, error('无法找到不可行的下界 p_lo'); end

    % 正式二分
    while (p_hi - p_lo) > tol_p
        pm = 0.5*(p_lo + p_hi);
        ok = isOK_fun(pm);
        hist = [hist; pm, ok]; %#ok<AGROW>
        if ok
            p_hi = pm;
        else
            p_lo = pm;
        end
    end
    p_star = p_hi;
end

%% -------------------- 环带法：最小径向间隙（若 >=0 则安全） --------------------
function gmin = ring_gap_min(p, R_turn, w, e, d_head, d_body, ANG_SAMPLES, MAXIT_NEWTON)
% 给定 p，计算围绕 θ* 的一段角域内，内圈外包络 与 外圈内包络 的最小半径差
    b = p/(2*pi);
    theta_end = R_turn / b;
    th = linspace(theta_end - pi, theta_end + pi, ANG_SAMPLES).';
    [Rout_in, Rin_out] = ring_profiles(th, b, w, e, d_body, d_head, MAXIT_NEWTON);
    % Rin_out 对应的是 theta+2pi 处的几何，所以要和 Rout_in(theta) 比较
    gap = Rin_out - Rout_in; 
    gmin = min(gap);
end

function [Rout_in, Rin_out] = ring_profiles(th, b, w, e, d_inner, d_outer, MAXIT_NEWTON)
% 计算：
%  - 内圈（盘入）在角 th 处的“外侧包络半径” Rout_in(th; d_inner)
%  - 外圈（盘出）在角 th+2π 处的“内侧包络半径” Rin_out(th+2π; d_outer)
% 方法：把单块板凳视为“孔连线为主轴”的矩形，求四角点相对极径的 min/max
    N = numel(th);
    Rout_in = zeros(N,1);
    Rin_out = zeros(N,1);
    for k = 1:N
        % 内圈（d_inner）：角 th
        [rmax_in, ~] = bench_radius_envelope(th(k), d_inner, b, w, e, MAXIT_NEWTON);
        % 外圈（d_outer）：角 th+2π
        [~, rmin_out] = bench_radius_envelope(th(k)+2*pi, d_outer, b, w, e, MAXIT_NEWTON);
        % 我们要：内圈取“外侧包络”(rmax)，外圈取“内侧包络”(rmin)
        Rout_in(k) = rmax_in;
        Rin_out(k) = rmin_out;
    end
end

function [rmax, rmin] = bench_radius_envelope(theta, dlen, b, w, e, MAXIT_NEWTON)
% 在给定中心角 theta 处，构造“一节板凳”的矩形几何，返回四角点 r 的 max/min
% 两孔中心：在螺线上，角分别为 theta 与 phi（使孔距 = dlen）
    phi = solve_next_phi(theta, dlen, b, MAXIT_NEWTON);
    % 两孔坐标
    ri = b*theta;  rj = b*phi;
    pi = [ri*cos(theta);  ri*sin(theta)];
    pj = [rj*cos(phi);    rj*sin(phi)];
    dvec = pj - pi; 
    D = norm(dvec); % 使用 norm 更通用
    u = dvec / D; 
    n = [-u(2); u(1)]; % 更直接的旋转
    % 板长
    Li = dlen + 2*e;
    % 板的几何中心
    c = 0.5*(pi + pj);
    % 四角（相对于板中心 c）
    v1 =  0.5*Li*u + 0.5*w*n;
    v2 =  0.5*Li*u - 0.5*w*n;
    % 全局坐标
    p1 = c + v1;
    p2 = c + v2;
    p3 = c - v1;
    p4 = c - v2;
    rs = [norm(p1), norm(p2), norm(p3), norm(p4)];
    rmax = max(rs); 
    rmin = min(rs);
end


function phi = solve_next_phi(theta_prev, di, b, MAXIT_NEWTON)
% 解 phi>theta_prev，使 ||r(phi)-r(theta_prev)|| = di
    th = theta_prev;
    lb = th + 1e-14;
    % 初始猜测 phi
    phi_guess = th + di / (b * max(th, 1e-9)); % 局部圆弧近似
    ub = th + 2 * di / (b * max(th, 1e-9));    % 小圆近似上界
    phi = min(max(phi_guess, lb), ub);
    di_sq = di^2;

    for it=1:MAXIT_NEWTON
        F = chordF(th, phi, b) - di_sq;
        if abs(F) < 1e-14, break; end
        dF = dF_dphi(th, phi, b);
        
        if abs(dF) < 1e-12 % 避免除以零
            step = -F * 1e12; 
        else
            step = -F/dF;
        end
        
        phi_new = phi + step;
        
        % 简单的步长控制，防止跳出合理范围
        if phi_new <= lb || phi_new >= ub
            phi_new = phi + step/2;
            if phi_new <= lb || phi_new >= ub
                 phi_new = 0.5*(phi + lb); % 如果还是不行就回退
            end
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

%% -------------------- 单股盘入：全链 + SAT 碰撞校核 --------------------
function ok = oneway_is_feasible(p, theta1_0, R_TURN, w, e, L1, Lx, N_board, N_STEPS, SEP_TOL, MAXIT_NEWTON)
    b = p/(2*pi);
    theta_end = R_TURN / b;
    [U0,~] = U_of_theta(theta1_0);
    [U1,~] = U_of_theta(theta_end);
    th_init = theta1_0; % 保留初始猜测值
    for k = 1:N_STEPS
        Uk = U0 + (U1-U0)*k/N_STEPS;
        th = theta_from_U(Uk, th_init);
        th_init = th; % 更新下一次迭代的初始猜测
        thetas = chain_thetas_at_theta1(th, b, L1, Lx, e, N_board, MAXIT_NEWTON);
        geoms  = bench_geoms(thetas, L1, Lx, w, e, b);
        if any_collision(geoms, SEP_TOL)
            ok = false; return;
        end
    end
    ok = true;
end

function [U, Up] = U_of_theta(theta)
    s  = sqrt(1 + theta.^2);
    U  = theta.*s + asinh(theta);
    Up = 2*s;
end

function theta = theta_from_U(Utar, theta_init)
    theta = theta_init;
    for it=1:50
        [Uval, Up] = U_of_theta(theta);
        f = Uval - Utar;
        if abs(f) < 1e-12, break; end
        theta = theta - f / Up;
    end
end

function thetas = chain_thetas_at_theta1(theta1, b, L1, Lx, e, N_board, MAXIT_NEWTON)
    d = zeros(N_board,1);
    d(1)         = L1 - 2*e;
    d(2:N_board) = Lx - 2*e;
    thetas = zeros(N_board+1,1);
    thetas(1) = theta1;
    for i=1:N_board
        thetas(i+1) = solve_next_phi(thetas(i), d(i), b, MAXIT_NEWTON);
    end
end

function geoms = bench_geoms(thetas, L1, Lx, w, e, b)
    N_board = numel(thetas)-1;
    geoms = cell(N_board,1);
    for i=1:N_board
        th_i   = thetas(i);
        th_ip1 = thetas(i+1);
        ri = b*th_i;  rj = b*th_ip1;
        pi = [ri*cos(th_i);   ri*sin(th_i)];
        pj = [rj*cos(th_ip1); rj*sin(th_ip1)];
        dvec = pj - pi; 
        u = dvec / norm(dvec); 
        n = [-u(2); u(1)];
        Li = (i==1)*L1 + (i>1)*Lx;
        c = 0.5*(pi + pj);
        geom.c  = c;
        geom.u  = u;
        geom.n  = n;
        geom.hl = 0.5*Li;
        geom.hw = 0.5*w;
        geoms{i} = geom;
    end
end

function hp = hproj(g, a)
    hp = g.hl*abs(dot(a, g.u)) + g.hw*abs(dot(a, g.n));
end

function sep = sep_on_axis(gi, gj, a)
    a = a / norm(a);
    dc = gj.c - gi.c;
    sep = abs(dot(a, dc)) - hproj(gi, a) - hproj(gj, a);
end

function tf = rects_overlap(gi, gj, SEP_TOL)
    axes = [gi.u, gi.n, gj.u, gj.n];
    for k=1:4
        if sep_on_axis(gi, gj, axes(:,k)) > SEP_TOL
            tf = false; return;
        end
    end
    tf = true;
end

function tf = any_collision(geoms, SEP_TOL)
    N = numel(geoms);
    rs = zeros(N,1);
    for i=1:N, rs(i) = norm(geoms{i}.c); end
    RAD_BAND = 0.5*(3.41 + 2.20) + 0.30; % 粗滤带宽
    for i=1:N
        for j=i+2:N
            if abs(rs(i)-rs(j)) > RAD_BAND, continue; end
            if rects_overlap(geoms{i}, geoms{j}, SEP_TOL)
                tf = true; return;
            end
        end
    end
    tf = false;
end