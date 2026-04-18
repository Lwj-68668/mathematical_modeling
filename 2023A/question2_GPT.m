%% bench_dragon_result2.m
% 第二问（修正版）：以“非相邻板凳出现**面积重叠**”为碰撞判据，
% 并加入“龙头内圈曲率极限（两端到圆心半径的最小值 = L1/2）”作为‘不能再继续盘入’的另一个事件。
% 输出终止时刻位形与速度到 result2.xlsx，含详细诊断。
% Author: ChatGPT

clear; clc;

%% ------------------ 常量与参数（SI：m, s, rad） ------------------
p  = 0.55;              % 螺距 (m)
b  = p/(2*pi);          % r = b*theta (m/rad)
v  = 1.0;               % 龙头前把手切向速度 (m/s)
N_board   = 223;        % 板凳总数
N_handle  = N_board + 1;% 把手中心个数
theta1_0  = 32*pi;      % 初始龙头角度（第16圈 A 点，A取0）
w  = 0.30;              % 板凳宽度 (m)
a  = w/2;               % 半宽 (m)
e  = 0.275;             % 孔中心到各自最近板头距离 (m)
L1 = 3.41;              % 龙头板长 (m)
Lx = 2.20;              % 龙身/尾板长 (m)

% 同板两孔中心距（刚性弦长约束）
d = zeros(N_board,1);
d(1)           = L1 - 2*e;      % = 2.86 m
d(2:N_board)   = Lx - 2*e;      % = 1.65 m

% 搜索控制（以“龙头角 theta1”为自变量）
dtheta_coarse = -1.0;  % 粗扫步长（负号=顺时针）
bisect_iter   = 36;     % 二分迭代次数
verbose_every = 5;      % 粗扫打印频率

% 输出文件
filename = 'result2.xlsx';
if exist(filename,'file'), delete(filename); end

fprintf('==== 第二问（修正版）开始 ====\n');
fprintf('p=%.3f m, b=%.9f m/rad, v=%.2f m/s, theta1(0)=%.6f rad\n', p,b,v,theta1_0);

%% ------------------ 三类事件的候选根（用 theta1 二分） ------------------
% 1) 面积重叠：G(theta1)=0 的最外侧根（G=min_{|i-j|>=2} max_k s_raw）
root_G = bracket_and_bisect(@(th) G_overlap_indicator(th, d, L1, Lx, w, e, b), ...
                            theta1_0, dtheta_coarse, bisect_iter, verbose_every, 'AREA_OVERLAP', b); % <-- 修改点 1

% 2) 龙头曲率极限：H(theta1)=0 的最外侧根（H=min(||F1||,||R1||)-L1/2）
root_H = bracket_and_bisect(@(th) head_curv_indicator(th, d, L1, Lx, w, e, b), ...
                            theta1_0, dtheta_coarse, bisect_iter, verbose_every, 'HEAD_CURVATURE', b); % <-- 修改点 2

% 3) 极点（保底）
[U0,~] = U_of_theta(theta1_0); [U_zero,~] = U_of_theta(0);
t_pole = (b/(2*v))*(U0 - U_zero);
root_P.theta1 = 0; root_P.t = t_pole; root_P.ok = true; root_P.meta = struct('type','POLE');

% 取最早（时间最小）
cands = [root_struct_to_row(root_G), root_struct_to_row(root_H), root_struct_to_row(root_P)];
[~, idx_min] = min([cands.t]);
best = cands(idx_min);

% 终止诊断打印
print_terminal(best);

%% ------------------ 终止时刻完整位形与速度，写 Excel ------------------
[thetas, dthetas, geom1] = chain_thetas_and_dots_at_theta1(best.theta1, v, b, d, L1, Lx, w, e);
[x, y, vx, vy, spd] = xy_and_v_from_thetas(thetas, dthetas, b);

write_result_tables_Q2(filename, x, y, spd, best);
write_diagnostics_sheet(filename, best, thetas, x, y, vx, vy, geom1);

fprintf('== 已写入 %s ：《表1 位置》《表2 速度》《诊断》 ==\n', filename);
fprintf('完成。\n');

%% ============================ 函数区 ============================

function S = root_struct_to_row(R)
    if nargin==0 || isempty(R)
        S = struct('theta1',NaN,'t',Inf,'type','NA','ok',false,'meta',struct());
        return;
    end
    S = R;
    if ~isfield(S,'type'), S.type='NA'; end
    if ~isfield(S,'ok'),   S.ok=false;  end
end

function print_terminal(best)
    fprintf('\n==== 终止判定 ====\n');
    fprintf('终止类型：%s\n', best.type);
    fprintf('theta1* = %.9f rad\n', best.theta1);
    fprintf('t*      = %.6f s\n',  best.t);
    if isfield(best,'meta') && isfield(best.meta,'extra')
        E = best.meta.extra;
        if isfield(E,'pair_i')
            fprintf('最先发生面积重叠的板凳对：i=%d, j=%d（|i-j|>=2）\n', E.pair_i, E.pair_j);
            fprintf('该对的 pair 指标 G_ij = max_k s_raw = %.3e（=0触碰，<0重叠）\n', E.Gij);
            fprintf('在四轴上的 s_raw = [%.3e, %.3e, %.3e, %.3e]\n', E.s_raw(1),E.s_raw(2),E.s_raw(3),E.s_raw(4));
        end
        if isfield(E,'rF') && isfield(E,'rR')
            fprintf('龙头曲率极限：min(||F1||,||R1||)=%.6f m，L1/2=%.6f m\n', ...
                    min(E.rF,E.rR), E.L1_over_2);
        end
    end
    fprintf('==================\n\n');
end

%% -------- 面积重叠事件：G(theta1)=0 的根 --------
function out = G_overlap_indicator(theta1, d, L1, Lx, w, e, b)
% 返回用于“二分”的值：
%   G(theta1) = min_{|i-j|>=2} G_ij,  其中 G_ij = max_k s_raw(k)
% 含诊断：达到 G 的那一对（i,j）及其四轴 s_raw
    [thetas,~,~] = chain_thetas_and_dots_at_theta1(theta1, 1.0, b, d, L1, Lx, w, e); %#ok<ASGLU>
    geoms = cell(223,1);
    for i = 1:223
        Li = (i==1)*L1 + (i>1)*Lx;
        geoms{i} = bench_geom(thetas(i), thetas(i+1), Li, w, e, b);
    end
    Gmin = inf; pair_i = NaN; pair_j = NaN; s_raw_best = [NaN NaN NaN NaN];
    for i = 1:223
        for j = i+2:223 % 非相邻
            [gij, sraw] = pair_Gij(geoms{i}, geoms{j});
            if gij < Gmin
                Gmin = gij; pair_i=i; pair_j=j; s_raw_best = sraw;
            end
        end
    end
    out.value = Gmin;         % >0: 分离; =0: 接触; <0: 重叠
    out.ok    = true;
    out.extra = struct('pair_i',pair_i,'pair_j',pair_j,'s_raw',s_raw_best,'Gij',Gmin);
end

function [gij, sraw] = pair_Gij(gi, gj)
% G_ij = max_k s_raw(k), k in {ui,ni,uj,nj}
    axes = [gi.u, gi.n, gj.u, gj.n];  % 2x4
    dC   = gj.c - gi.c;
    sraw = zeros(1,4);
    for k=1:4
        a = axes(:,k); a = a/norm(a);
        sraw(k) = abs(dot(a,dC)) - gi.hproj(a) - gj.hproj(a);
    end
    gij = max(sraw); % 关键：max，而非 min(max(0,·))
end

%% -------- 龙头曲率极限事件：H(theta1)=0 的根 --------
function out = head_curv_indicator(theta1, d, L1, Lx, w, e, b)
% H(theta1) = min(||F1||, ||R1||) - L1/2
% >=0 可行；=0 极限；<0 不可行
    [~,~,geom1] = chain_thetas_and_dots_at_theta1(theta1, 1.0, b, d, L1, Lx, w, e);
    rF = norm(geom1.fpt); rR = norm(geom1.rpt);
    H = min(rF, rR) - L1/2;
    out.value = H;
    out.ok    = true;
    out.extra = struct('rF',rF,'rR',rR,'L1_over_2',L1/2);
end

%% -------- 通用：粗扫 + 二分（找“最外侧”根） --------
function root = bracket_and_bisect(fun_indicator, theta10, dth, bisN, verbose_every, label, b) % <-- 修改点 3
% fun_indicator(theta1) 返回 struct {value, ok, extra}
% 找到从 theta10 递减到 0 的最外侧根（由 >0 过渡到 <=0，或由 >=0 过渡到 <0）
    theta_hi = theta10;
    F_hi = fun_indicator(theta_hi); val_hi = F_hi.value;
    step_id = 0;
    fprintf('[%s] 粗扫：theta1 从 %.6f 递减，步长 %.3f rad\n', label, theta10, dth);

    bracket_found = false;
    while theta_hi > 0
        theta_lo = max(theta_hi + dth, 0);
        F_lo = fun_indicator(theta_lo); val_lo = F_lo.value;
        step_id = step_id + 1;
        if mod(step_id, verbose_every)==1
            fprintf('  [%s] theta∈[%.6f, %.6f]: f_hi=%.3e, f_lo=%.3e\n', ...
                label, theta_hi, theta_lo, val_hi, val_lo);
        end
        % 需要覆盖两种可能的符号模式：
        % 面积重叠/曲率极限：从“安全”(>0 或 >=0) 过渡到“不安全”(<=0 或 <0)
        if (val_hi > 0 && val_lo <= 0) || (val_hi >= 0 && val_lo < 0)
            bracket_found = true; break;
        end
        theta_hi = theta_lo; F_hi = F_lo; val_hi = val_lo;
        if theta_hi <= 0, break; end
    end

    if ~bracket_found
        % 未找到：说明直到极点也未触发该事件（把根视为 theta=0）
        [U0,~] = U_of_theta(theta10); [Ue,~] = U_of_theta(0);
        root.theta1 = 0;
        root.t      = (b/(2*1.0))*(U0 - Ue);  % v=1.0 只是占位；外层会用真 v 统一换算
        root.ok     = false;
        root.type   = label;
        root.meta   = struct('extra',F_hi.extra);
        return;
    end

    % 二分（取“最外侧”安全边界：f(hi) > 0/≥0，f(lo) ≤ 0/<0）
    lo = theta_lo; hi = theta_hi;
    for it=1:bisN
        mid = 0.5*(lo+hi);
        Fm  = fun_indicator(mid);
        if Fm.value > 0  % 仍安全：把上界收缩到 mid
            hi = mid;
        else             % 不安全：把下界收缩到 mid
            lo = mid;
        end
    end
    theta_star = hi;                 % 最后“安全”的最外侧值
    [U0,~] = U_of_theta(theta10); [Ue,~] = U_of_theta(theta_star);
    t_star = (b/(2*1.0))*(U0 - Ue);  % v=1.0 只是占位；外层统一用真 v 计算
    root.theta1 = theta_star;
    root.t      = t_star;
    root.ok     = true;
    root.type   = label;
    % 记录在 theta_star 处的诊断
    Fstar = fun_indicator(theta_star);
    root.meta   = struct('extra',Fstar.extra);
end

%% ---------- 链式角度与角速度（并返回龙头几何） ----------
function [theta, dtheta, geom1] = chain_thetas_and_dots_at_theta1(theta1, v, b, d, L1, Lx, w, e)
    theta  = zeros(224,1);
    dtheta = zeros(224,1);
    theta(1)  = theta1;
    dtheta(1) = - v / ( b*sqrt(1 + theta1^2) );

    for i = 1:223
        th_prev = theta(i);
        di = d(i);
        phi0 = th_prev + di/(b*max(th_prev,1e-9));
        theta(i+1) = solve_next_theta(th_prev, di, phi0, b);

        [A,B] = partials(th_prev, theta(i+1), b);
        dtheta(i+1) = - (A/B) * dtheta(i);
    end

    % 龙头几何
    geom1 = bench_geom(theta(1), theta(2), L1, w, e, b);
end

%% ---------- bench 几何与 SAT 基元 ----------
function geom = bench_geom(theta_i, theta_ip1, Li, w, e, b)
    % 两孔中心
    pi  = [b*theta_i  * cos(theta_i);  b*theta_i  * sin(theta_i)];
    pip = [b*theta_ip1* cos(theta_ip1); b*theta_ip1* sin(theta_ip1)];
    dvec = pip - pi; D = norm(dvec);
    ui = dvec / D;
    ni = [0 -1; 1 0]*ui;

    % 前/后板头
    fpt = pi  - e*ui;      % 前板头
    rpt = pip + e*ui;      % 后板头
    ci  = 0.5*(fpt + rpt); % 几何中心

    % 投影半径（在轴 a 上）
    halfL = Li/2; halfW = w/2;
    hproj = @(aaxis) halfL*abs(dot(aaxis,ui)) + halfW*abs(dot(aaxis,ni));

    geom = struct('c',ci,'u',ui,'n',ni,'hproj',hproj,'fpt',fpt,'rpt',rpt);
end

function [x,y,vx,vy,spd] = xy_and_v_from_thetas(theta, dtheta, b)
    x = b*theta.*cos(theta);
    y = b*theta.*sin(theta);
    vx = b*dtheta.*(cos(theta)-theta.*sin(theta));
    vy = b*dtheta.*(sin(theta)+theta.*cos(theta));
    spd = hypot(vx,vy);
end

%% ---------- 写 Excel ----------
function write_result_tables_Q2(filename, x, y, spd, best)
    cols_t = 1; % 只有终止时刻一列
    time_headers = {sprintf('t* = %.6f s', best.t)};

    % 行选择：龙头、身(1/51/101/151/201)、龙尾(后)
    idx_head = 1;
    idx_body = @(k) 1 + k;
    rows_sel = [idx_head, idx_body(1), idx_body(51), idx_body(101), ...
                idx_body(151), idx_body(201), 224];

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

    vals = rows_sel;
    for r = 1:numel(vals)
        C2(1+r, 2:end) = num2cell(round(spd(vals(r), cols_t), 6));
    end
    writecell(C2, filename, 'Sheet','表2 速度','Range','A1');
end

function write_diagnostics_sheet(filename, best, thetas, x, y, vx, vy, geom1)
    S = {};
    S(end+1,:) = {'终止类型', best.type};
    S(end+1,:) = {'终止时间 t* (s)', round(best.t,6)};
    S(end+1,:) = {'终止龙头角 theta1* (rad)', round(best.theta1,9)};
    if isfield(best,'meta') && isfield(best.meta,'extra')
        E = best.meta.extra;
        if isfield(E,'pair_i')
            S(end+1,:) = {'面积重叠对 i', E.pair_i};
            S(end+1,:) = {'面积重叠对 j', E.pair_j};
            S(end+1,:) = {'G_ij = max s_raw', E.Gij};
            S(end+1,:) = {'s_raw[ui,ni,uj,nj]', sprintf('%.3e, %.3e, %.3e, %.3e',E.s_raw)};
        end
        if isfield(E,'rF')
            S(end+1,:) = {'龙头 r_F (m)', round(E.rF,6)};
            S(end+1,:) = {'龙头 r_R (m)', round(E.rR,6)};
            S(end+1,:) = {'L1/2 (m)', round(E.L1_over_2,6)};
        end
    end

    % 代表把手
    idxs = [1, 1+1, 1+51, 1+101, 1+151, 1+201, 224];
    S(end+1,:) = {'-- 代表把手 --','索引'};
    for k = 1:numel(idxs)
        i = idxs(k);
        ring = floor(thetas(i)/(2*pi));
        S(end+1,:) = {sprintf('idx=%d: ring',i), ring};
        S(end+1,:) = {sprintf('idx=%d: theta(rad)',i), round(thetas(i),9)};
        S(end+1,:) = {sprintf('idx=%d: x(m)',i), round(x(i),6)};
        S(end+1,:) = {sprintf('idx=%d: y(m)',i), round(y(i),6)};
        S(end+1,:) = {sprintf('idx=%d: vx(m/s)',i), round(vx(i),6)};
        S(end+1,:) = {sprintf('idx=%d: vy(m/s)',i), round(vy(i),6)};
    end

    % 龙头端点半径（便于复核 H=0）
    S(end+1,:) = {'-- 龙头端点半径 --',''};
    S(end+1,:) = {'||F1|| (m)', round(norm(geom1.fpt),6)};
    S(end+1,:) = {'||R1|| (m)', round(norm(geom1.rpt),6)};

    writecell(S, filename, 'Sheet','诊断','Range','A1');
end

%% ---------- 数学/几何基元 ----------
function [U, Up] = U_of_theta(theta)
    s = sqrt(1+theta.^2);
    U  = theta.*s + asinh(theta);
    Up = 2*s;
end

function phi = solve_next_theta(theta_prev, di, phi0, b)
    th  = theta_prev;
    lb  = th + 1e-12;
    ub  = th + 2*di/(b*max(th,1e-9));
    phi = min(max(phi0, lb), ub);

    for it = 1:60
        F  = chordF(th, phi, b) - di^2;
        dF = dF_dphi(th, phi, b);
        step   = - F / dF;
        phi_new = phi + step;

        while (phi_new <= lb) || (phi_new >= ub) || ~isfinite(phi_new)
            step = step/2; phi_new = phi + step;
            if abs(step) < 1e-14, break; end
        end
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
    dlt = th - ph;
    val = b^2*(th^2 + ph^2 - 2*th*ph*cos(dlt));
end

function dFdphi = dF_dphi(th, ph, b)
    dlt = th - ph;
    dFdphi = 2*b^2*( ph - th*cos(dlt) - th*ph*sin(dlt) );
end

function [dFdth, dFdphi] = partials(th, ph, b)
    dlt = th - ph;
    dFdth  = 2*b^2*( th - ph*cos(dlt) + th*ph*sin(dlt) );
    dFdphi = 2*b^2*( ph - th*cos(dlt) - th*ph*sin(dlt) );
end