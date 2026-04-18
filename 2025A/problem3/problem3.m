function result = solve_problem3_singlefile()
% solve_problem3_singlefile
% 单文件版：D1→L1 三弹体积遮挡最优 + Excel 导出（result1.xlsx）
% 数学原理与 Python 版本完全一致；默认开启“16点并行判定”。
%
% 用法：
%   >> parpool('threads');   % 可选：开启线程池
%   >> result = solve_problem3_singlefile();

%% ========= 全局/求解配置 =========
USE_PARFOR_POINTS = true;   % 体积遮挡的16采样点并行
USE_PARFOR_INNER  = false;  % 进化内试探解评估并行（可按机器性能打开）
USE_PARFOR_RESTART= true;   % 多重重启并行

% 进化与抛光参数（与 Python 同步）
OPT_RESTARTS = 4;
OPT_GENS     = 220;
OPT_POP      = 120;

% 常量（严格一致）
g = 9.8;
R = 10.0;                 % 烟雾球有效半径
SINK_V = 3.0;             % 下沉速度
ACTIVE_S = 20.0;          % 激活后最多20s
Z0 = 1800.0;              % 无人机固定高度
D1_XY0 = [17800.0, 0.0];  % D1 初始水平位置

L1_0 = [20000.0, 0.0, 2000.0];  % L1 初始位置
SPEED_L = 300.0;
U_L = -L1_0 / norm(L1_0);

% 冰雕圆柱
CYL_R = 7.0;
CYL_Z_MIN = 0.0;
CYL_Z_MAX = 10.0;
CYL_CENTER_XY = [0.0, 200.0];

% 引信物理上界
T_FUSE_MAX = sqrt(2*Z0/g) - 1e-6;     % ≈19.17
FUSE_UB    = T_FUSE_MAX - 1e-4;

% 步长
DT_EVAL   = 0.02;
DT_EXPORT = 0.001;

% 三弹八维边界 [theta, v, t1, d12, d23, f1, f2, f3]
BOUNDS3 = [ ...
    -pi,  +pi;     % theta
     70,  140;     % v
      0,   65;     % t1
      1,   80;     % d12
      1,   80;     % d23
   0.05, FUSE_UB;  % f1
   0.05, FUSE_UB;  % f2
   0.05, FUSE_UB]; % f3

% 体积遮挡：上/下各8点，共16点
CYL_FACE_PTS = cylinder_face_samples(8, CYL_CENTER_XY, CYL_R, CYL_Z_MIN, CYL_Z_MAX);

% params 结构体
params = struct('g',g,'R',R,'SINK_V',SINK_V,'ACTIVE_S',ACTIVE_S,'Z0',Z0, ...
    'D1_XY0',D1_XY0,'L1_0',L1_0,'SPEED_L',SPEED_L,'U_L',U_L, ...
    'CYL_R',CYL_R,'CYL_Z_MIN',CYL_Z_MIN,'CYL_Z_MAX',CYL_Z_MAX,'CYL_CENTER_XY',CYL_CENTER_XY, ...
    'T_FUSE_MAX',T_FUSE_MAX,'FUSE_UB',FUSE_UB, ...
    'DT_EVAL',DT_EVAL,'DT_EXPORT',DT_EXPORT, ...
    'CYL_FACE_PTS',CYL_FACE_PTS, ...
    'USE_PARFOR_POINTS',USE_PARFOR_POINTS);

%% ========= Problem 1（核对）=========
theta_to_origin = atan2(0 - D1_XY0(2), 0 - D1_XY0(1));
v_test   = 120.0; t_drop = 1.5; t_fuse = 3.6;
[total1, ~] = blocking_time_single(theta_to_origin, v_test, t_drop, t_fuse, params, DT_EXPORT);
fprintf('[Problem 1] total (体积遮挡) = %.3f s\n', total1);

%% ========= 问题3：多重重启（可并行） =========
if USE_PARFOR_RESTART && isempty(gcp('nocreate'))
    try
        parpool('threads');
    catch
        % ignore
    end
end

resultsX = cell(OPT_RESTARTS,1);
resultsF = zeros(OPT_RESTARTS,1);

if USE_PARFOR_RESTART
    parfor r = 1:OPT_RESTARTS
        [xr, fr] = run_one_restart(r, BOUNDS3, params, OPT_POP, OPT_GENS, USE_PARFOR_INNER);
        resultsX{r} = xr; resultsF(r) = fr;
    end
else
    for r = 1:OPT_RESTARTS
        [xr, fr] = run_one_restart(r, BOUNDS3, params, OPT_POP, OPT_GENS, USE_PARFOR_INNER);
        resultsX{r} = xr; resultsF(r) = fr;
    end
end

[bestF, idx] = max(resultsF);
BEST_X = resultsX{idx};
fprintf('[Final] union ≈ %.3f s\n', bestF);

%% ========= 导出（1ms 精评） =========
theta = BEST_X(1); v = BEST_X(2); t1 = BEST_X(3);
d12   = BEST_X(4); d23 = BEST_X(5); f1 = BEST_X(6); f2 = BEST_X(7); f3 = BEST_X(8);
t2 = t1 + d12; t3 = t1 + d12 + d23;

[~, iv1] = blocking_time_single(theta, v, t1, f1, params, DT_EXPORT);
[~, iv2] = blocking_time_single(theta, v, t2, f2, params, DT_EXPORT);
[~, iv3] = blocking_time_single(theta, v, t3, f3, params, DT_EXPORT);
union = merge_intervals({iv1, iv2, iv3});
total_union = sum(union(:,2) - union(:,1));

z1 = max(0.0, params.Z0 - 0.5*params.g*f1^2);
z2 = max(0.0, params.Z0 - 0.5*params.g*f2^2);
z3 = max(0.0, params.Z0 - 0.5*params.g*f3^2);
acts = [t1+f1, t2+f2, t3+f3];

u = [cos(theta), sin(theta)];
P_drop = [ params.D1_XY0 + v*t1*u, params.Z0; ...
           params.D1_XY0 + v*t2*u, params.Z0; ...
           params.D1_XY0 + v*t3*u, params.Z0 ];

P_act  = [ params.D1_XY0 + v*(t1+f1)*u, z1; ...
           params.D1_XY0 + v*(t2+f2)*u, z2; ...
           params.D1_XY0 + v*(t3+f3)*u, z3 ];

theta_deg_360 = mod(theta*180/pi, 360.0);

per_g_duration = [sum(iv1(:,2)-iv1(:,1),'omitnan'), ...
                  sum(iv2(:,2)-iv2(:,1),'omitnan'), ...
                  sum(iv3(:,2)-iv3(:,1),'omitnan')];
per_g_duration(isnan(per_g_duration)) = 0;

% ===== “表格”sheet（自定义中文表头）=====
headers = { ...
    '无人机运动方向(°)', '无人机运动速度(m/s)', '烟幕干扰弹编号', ...
    '烟幕干扰弹投放点的x坐标(m)','烟幕干扰弹投放点的y坐标(m)','烟幕干扰弹投放点的z坐标(m)', ...
    '烟幕干扰弹起爆点的x坐标(m)','烟幕干扰弹起爆点的y坐标(m)','烟幕干扰弹起爆点的z坐标(m)', ...
    '有效干扰时长(s)'};
rows = [ ...
    theta_deg_360, v, 1, P_drop(1,1), P_drop(1,2), P_drop(1,3), P_act(1,1), P_act(1,2), P_act(1,3), per_g_duration(1); ...
    theta_deg_360, v, 2, P_drop(2,1), P_drop(2,2), P_drop(2,3), P_act(2,1), P_act(2,2), P_act(2,3), per_g_duration(2); ...
    theta_deg_360, v, 3, P_drop(3,1), P_drop(3,2), P_drop(3,3), P_act(3,1), P_act(3,2), P_act(3,3), per_g_duration(3) ...
    ];
writecell([headers; num2cell(rows)], 'result1.xlsx', 'Sheet','表格');

% ===== Plan sheet =====
plan_tbl = table( ...
    theta, theta*180/pi, theta_deg_360, v, ...
    t1, t2, t3, f1, f2, f3, ...
    acts(1), acts(2), acts(3), ...
    acts(1)+min(params.ACTIVE_S, z1/params.SINK_V), ...
    acts(2)+min(params.ACTIVE_S, z2/params.SINK_V), ...
    acts(3)+min(params.ACTIVE_S, z3/params.SINK_V), ...
    z1, z2, z3, ...
    per_g_duration(1), per_g_duration(2), per_g_duration(3), ...
    total_union, ...
    'VariableNames', {'theta_rad','theta_deg','theta_deg_360','v_mps', ...
    't_drop_1','t_drop_2','t_drop_3','fuse_1','fuse_2','fuse_3', ...
    't_act_1','t_act_2','t_act_3','t_stop_1','t_stop_2','t_stop_3', ...
    'z_act_1','z_act_2','z_act_3','G1_duration','G2_duration','G3_duration','total_union_s'});
writetable(plan_tbl, 'result1.xlsx', 'Sheet','Plan', 'WriteMode','overwritesheet');

% ===== Grenade 1~3 sheet =====
g_tbl = table(P_drop(:,1),P_drop(:,2),P_drop(:,3),P_act(:,1),P_act(:,2),P_act(:,3), ...
    'VariableNames', {'drop_x','drop_y','drop_z','act_x','act_y','act_z'});
writetable(g_tbl, 'result1.xlsx', 'Sheet','Grenade 1~3', 'WriteMode','overwritesheet');

% ===== 每弹区间、并集区间 =====
write_interval_sheet(iv1, 'G1_intervals');
write_interval_sheet(iv2, 'G2_intervals');
write_interval_sheet(iv3, 'G3_intervals');
write_interval_sheet(union, 'Union');

fprintf('=== Final plan (D1→L1, 1ms 精评 | 体积遮挡判定) ===\n');
print_best('[Final]', BEST_X, total_union, params);

% 输出结果结构
result = struct('x',BEST_X,'total_union',total_union,'iv1',iv1,'iv2',iv2,'iv3',iv3,'union',union);
end

%% ================== 子函数（与 Python 版数学一致） ==================

function write_interval_sheet(ivs, sheetname)
if isempty(ivs)
    T = table([],[],[], 'VariableNames',{'start_s','end_s','duration_s'});
else
    T = table(ivs(:,1),ivs(:,2),ivs(:,2)-ivs(:,1), 'VariableNames',{'start_s','end_s','duration_s'});
end
writetable(T, 'result1.xlsx', 'Sheet',sheetname, 'WriteMode','overwritesheet');
end

function pts = cylinder_face_samples(n, center_xy, R, zmin, zmax)
angs = linspace(0, 2*pi, n+1); angs(end) = [];
pts = zeros(2*n,3);
for i=1:n
    x = center_xy(1) + R*cos(angs(i));
    y = center_xy(2) + R*sin(angs(i));
    pts(i,:)   = [x, y, zmin];
    pts(i+n,:) = [x, y, zmax];
end
end

function L = L1_pos(t, params)
t = t(:);
L = params.L1_0 + params.SPEED_L * (t.*params.U_L);
end

function d = distance_point_to_segment(P, A, B)
AP = P - A; AB = B - A;
ab2 = dot(AB, AB);
if ab2 < 1e-16
    d = norm(AP); return;
end
tau = max(0.0, min(1.0, dot(AP,AB)/ab2));
closest = A + tau*AB;
d = norm(P - closest);
end

function Sstar = closest_point_on_cylinder(P, params)
x = P(1); y = P(2); z = P(3);
wx = x - params.CYL_CENTER_XY(1);
wy = y - params.CYL_CENTER_XY(2);
rxy = hypot(wx, wy);
% 侧面最近点
if rxy < 1e-12
    lat_x = params.CYL_CENTER_XY(1) + params.CYL_R;
    lat_y = params.CYL_CENTER_XY(2);
else
    lat_x = params.CYL_CENTER_XY(1) + (wx/rxy)*params.CYL_R;
    lat_y = params.CYL_CENTER_XY(2) + (wy/rxy)*params.CYL_R;
end
lat_z = min(params.CYL_Z_MAX, max(params.CYL_Z_MIN, z));
P_lat = [lat_x, lat_y, lat_z];

% 顶/底
if rxy <= params.CYL_R
    top_x = x; top_y = y;
else
    top_x = params.CYL_CENTER_XY(1) + (wx/rxy)*params.CYL_R;
    top_y = params.CYL_CENTER_XY(2) + (wy/rxy)*params.CYL_R;
end
P_top = [top_x, top_y, params.CYL_Z_MAX];
P_bot = [top_x, top_y, params.CYL_Z_MIN];

d_lat = norm(P - P_lat);
d_top = norm(P - P_top);
d_bot = norm(P - P_bot);

if d_lat <= d_top && d_lat <= d_bot
    Sstar = P_lat;
elseif d_top <= d_bot
    Sstar = P_top;
else
    Sstar = P_bot;
end
end

function vals = occlusion_margin_vec(ts, P_act_xy, z_act, t_act, params)
% 返回 f(t) = max_k dist(P(t), L(t)->S_k) - R
T = numel(ts);
L = L1_pos(ts, params);                    % T x 3
P = [ P_act_xy(1)*ones(T,1), ...
      P_act_xy(2)*ones(T,1), ...
      z_act - params.SINK_V*(ts(:)-t_act) ];

K = size(params.CYL_FACE_PTS,1);
dmax = -inf(T,1);

if params.USE_PARFOR_POINTS
    D = -inf(T,K);
    parfor k = 1:K
        S = params.CYL_FACE_PTS(k,:);
        AB = bsxfun(@minus, S, L);       % T x 3
        AP = P - L;                      % T x 3
        ab2 = sum(AB.^2, 2);
        dotp = sum(AP.*AB, 2);
        tau = max(0, min(1, dotp ./ max(ab2, eps)));
        closest = L + AB.*tau;           % 隐式扩展
        d = sqrt(sum((P - closest).^2, 2));
        D(:,k) = d;
    end
    dmax = max(D, [], 2);
else
    for k = 1:K
        S = params.CYL_FACE_PTS(k,:);
        AB = bsxfun(@minus, S, L);
        AP = P - L;
        ab2 = sum(AB.^2, 2);
        dotp = sum(AP.*AB, 2);
        tau = max(0, min(1, dotp ./ max(ab2, eps)));
        closest = L + AB.*tau;
        d = sqrt(sum((P - closest).^2, 2));
        dmax = max(dmax, d);
    end
end

vals = dmax - params.R;
end

function [intervals] = single_smoke_intervals(theta, v, t_drop, t_fuse, params, dt)
% 体积遮挡（16点），事件驱动 + 二分
if ~(v>=70 && v<=140) || t_drop<0 || ~(t_fuse>=0 && t_fuse<=params.T_FUSE_MAX)
    intervals = zeros(0,2); return;
end
t_act = t_drop + t_fuse;
z_act = params.Z0 - 0.5*params.g*(t_fuse^2);
if z_act <= 1e-9, intervals = zeros(0,2); return; end

u = [cos(theta), sin(theta)];
P_act_xy = params.D1_XY0 + v*t_act*u;
t_end = t_act + min(params.ACTIVE_S, z_act/params.SINK_V);
if t_end <= t_act, intervals = zeros(0,2); return; end

ts = (t_act:dt:t_end).';
vals = occlusion_margin_vec(ts, P_act_xy, z_act, t_act, params);

intervals = zeros(0,2);
inside = (vals(1) <= 0);
if inside, start_t = ts(1); else, start_t = []; end

for i=1:numel(ts)-1
    f0 = vals(i); f1 = vals(i+1);
    t0 = ts(i);   t1 = ts(i+1);
    if f0<=0 && f1<=0
        if ~inside, start_t = t0; inside = true; end
    elseif f0>0 && f1>0
        if inside, intervals(end+1,:) = [start_t, t1]; inside = false; end %#ok<AGROW>
    else
        tc = refine_zero(t0, t1, f0, f1, P_act_xy, z_act, t_act, params);
        if f0>0 && f1<=0
            if ~inside, start_t = tc; inside = true; end
        elseif f0<=0 && f1>0
            if inside, intervals(end+1,:) = [start_t, tc]; inside = false; end %#ok<AGROW>
        end
    end
end

if inside && ~isempty(start_t)
    intervals(end+1,:) = [start_t, ts(end)]; %#ok<AGROW>
end

% 过滤极短区间
if ~isempty(intervals)
    dur = intervals(:,2) - intervals(:,1);
    intervals = intervals(dur >= 1e-3, :);
end
end

function tc = refine_zero(t0, t1, f0, f1, P_act_xy, z_act, t_act, params)
a = t0; b = t1; fa = f0; fb = f1;
for k=1:25
    m = 0.5*(a + b);
    fm = occlusion_margin_vec(m, P_act_xy, z_act, t_act, params);
    if fa*fm <= 0
        b = m; fb = fm;
    else
        a = m; fa = fm;
    end
    if (b - a) <= 1e-3, break; end
end
tc = 0.5*(a + b);
end

function [total, ivs] = blocking_time_single(theta, v, t_drop, t_fuse, params, dt)
ivs = single_smoke_intervals(theta, v, t_drop, t_fuse, params, dt);
if isempty(ivs)
    total = 0.0; return;
end
total = sum(ivs(:,2) - ivs(:,1));
end

function iv = merge_intervals(list_of_ivs)
% list_of_ivs: cell{n}, 每个为 Nx2
arr = [];
for i=1:numel(list_of_ivs)
    A = list_of_ivs{i};
    if ~isempty(A)
        arr = [arr; A]; %#ok<AGROW>
    end
end
if isempty(arr), iv = zeros(0,2); return; end
arr = sortrows(arr,1);
iv = arr(1,:);
for i=2:size(arr,1)
    s = arr(i,1); e = arr(i,2);
    if s <= iv(end,2) + 1e-9
        iv(end,2) = max(iv(end,2), e);
    else
        iv(end+1,:) = [s, e]; %#ok<AGROW>
    end
end
end

function val = blocking_time_three(theta, v, t1, d12, d23, f1, f2, f3, params, dt)
% 守恒性检查
if ~(v>=70 && v<=140) || t1<0 || d12<1 || d23<1
    val = 0.0; return;
end
fuse = [f1,f2,f3];
for k=1:3
    if fuse(k)<0 || fuse(k)>params.T_FUSE_MAX
        val = 0.0; return;
    end
    z = params.Z0 - 0.5*params.g*fuse(k)*fuse(k);
    if z <= 0
        val = 0.0; return;
    end
end

t2 = t1 + d12; t3 = t1 + d12 + d23;
iv1 = single_smoke_intervals(theta, v, t1, f1, params, dt);
iv2 = single_smoke_intervals(theta, v, t2, f2, params, dt);
iv3 = single_smoke_intervals(theta, v, t3, f3, params, dt);
U = merge_intervals({iv1, iv2, iv3});
if isempty(U), val = 0.0; else, val = sum(U(:,2) - U(:,1)); end
end

function [th, v, t_drop, fu] = seed_single_constructive_improved(params)
best_total = -inf; best = [];
t_grid = linspace(6.0, 70.0, 64);
fuse_list = [0.3, 0.5, 0.8, 1.2, 1.8, 2.5, 3.5, 5.0, 7.0, 10.0, 14.0, 16.0, 18.0];
for t_act = t_grid
    L = L1_pos(t_act, params);
    S_star = closest_point_on_cylinder(L, params);
    A = L; B = S_star;
    dz = B(3) - A(3);
    for t_fuse = fuse_list
        if t_fuse > params.T_FUSE_MAX, continue; end
        z_act = params.Z0 - 0.5*params.g*(t_fuse^2);
        if z_act <= 0, continue; end
        if abs(dz) < 1e-9, continue; end
        s = (z_act - A(3)) / dz;
        if s < 0 || s > 1, continue; end
        Q = A + s*(B - A);
        Pxy = Q(1:2);
        delta = Pxy - params.D1_XY0;
        dist = norm(delta);
        if t_act <= 0, continue; end
        v_req = dist / t_act;
        if v_req>=70 && v_req<=140
            theta = atan2(delta(2), delta(1));
            t_drop = t_act - t_fuse;
            total = blocking_time_three(theta, v_req, t_drop, 19.0, 19.0, t_fuse, t_fuse, t_fuse, params, 0.02); % 先粗评
            if total > best_total
                best_total = total;
                best = [theta, v_req, t_drop, t_fuse];
            end
        end
    end
end
if isempty(best)
    theta = atan2(0 - params.D1_XY0(2), 0 - params.D1_XY0(1));
    th = theta; v = 120.0; t_drop = 2.0; fu = min(1.0, params.FUSE_UB);
else
    th = best(1); v = best(2); t_drop = best(3); fu = best(4);
end
end

function [x_best, f_best] = local_refine_three(x0, params, dt, iters, sigma, seed)
if nargin<5 || isempty(sigma)
    sigma = [0.01, 0.8, 0.3, 0.6, 0.6, 0.15, 0.15, 0.15];
end
if nargin<6, seed = 2025; end
rng(seed);
x_best = wrap_bounds(x0, params);
f_best = blocking_time_three(x_best(1), x_best(2), x_best(3), x_best(4), x_best(5), x_best(6), x_best(7), x_best(8), params, dt);
T = 0.25;
for it=1:iters
    cand = x_best + sigma .* randn(1,8);
    cand = wrap_bounds(cand, params);
    f_cand = blocking_time_three(cand(1), cand(2), cand(3), cand(4), cand(5), cand(6), cand(7), cand(8), params, dt);
    if (f_cand > f_best) || (rand < exp((f_cand - f_best)/max(1e-9, T)))
        x_best = cand; f_best = f_cand;
    end
    T = T*0.996; sigma = sigma*0.997;
end
end

function [x_best, f_best] = local_refine_t3f3(theta, v, t1, d12, f1, f2, t3, f3, params, dt, iters, sig_d23, sig_f3, seed)
if nargin<11, iters=400; end
if nargin<12, sig_d23=1.0; end
if nargin<13, sig_f3 =0.20; end
if nargin<14, seed=7; end
rng(seed);
d23 = t3 - (t1 + d12);
x_best = [theta, v, t1, d12, d23, f1, f2, f3];
f_best = blocking_time_three(theta, v, t1, d12, d23, f1, f2, f3, params, dt);
for it=1:iters
    d23_c = max(1.0, d23 + sig_d23*randn());
    f3_c  = min(params.FUSE_UB, max(0.05, f3 + sig_f3*randn()));
    x_c = [theta, v, t1, d12, d23_c, f1, f2, f3_c];
    f_c = blocking_time_three(x_c(1), x_c(2), x_c(3), x_c(4), x_c(5), x_c(6), x_c(7), x_c(8), params, dt);
    if f_c > f_best
        d23 = d23_c; f3 = f3_c; x_best = x_c; f_best = f_c;
    end
end
end

function [x_best, f_best] = run_one_restart(seed_base, BOUNDS3, params, POP, GENS, USE_PARFOR_INNER)
% 目标函数
obj_fun = @(x) blocking_time_three(x(1),x(2),x(3),x(4),x(5),x(6),x(7),x(8), params, params.DT_EVAL);

% 构造性种子
[th0, v0, tdrop0, f0] = seed_single_constructive_improved(params);
seed = [th0, v0, tdrop0, 19.0, 19.0, min(f0, params.FUSE_UB), min(f0, params.FUSE_UB), min(f0, params.FUSE_UB)];

% JADE 初始化
rng(321 + seed_base);
[pop, fit, muF, muCR, archive] = jade_init(BOUNDS3, POP, obj_fun);
pop(1,:) = seed; fit(1) = obj_fun(seed);

last_best = max(fit); stagn = 0;

for g=1:GENS
    [pop, fit, muF, muCR, archive] = jade_ask(pop, fit, muF, muCR, archive, BOUNDS3, obj_fun, USE_PARFOR_INNER);
    [cur_best, ib] = max(fit); cur_x = pop(ib,:);
    if mod(g,40)==0
        print_best(sprintf('[Restart %d] Gen %d/%d', seed_base, g, GENS), cur_x, cur_best, params);
    end
    if cur_best <= last_best + 1e-6
        stagn = stagn + 1;
    else
        stagn = 0;
    end
    last_best = cur_best;
    if stagn >= 60 && g > 100, break; end
end

[~, ib] = max(fit);
x_r = pop(ib,:); f_r = fit(ib);
print_best(sprintf('[Restart %d] EA result', seed_base), x_r, f_r, params);

% 抛光 1：8D
[x_ref, f_ref] = local_refine_three(x_r, params, params.DT_EVAL, 280, [], 1000+seed_base);
print_best(sprintf('[Restart %d] Refined-8D', seed_base), x_ref, f_ref, params);

% 抛光 2：(t3,f3)
theta = x_ref(1); v = x_ref(2); t1 = x_ref(3); d12 = x_ref(4); d23 = x_ref(5); f1 = x_ref(6); f2 = x_ref(7); f3 = x_ref(8);
t3 = t1 + d12 + d23;
[x_ref2, f_ref2] = local_refine_t3f3(theta, v, t1, d12, f1, f2, t3, f3, params, params.DT_EVAL, 480, 1.0, 0.20, 2000+seed_base);
print_best(sprintf('[Restart %d] Refined-(t3,f3)', seed_base), x_ref2, f_ref2, params);

if f_ref2 > f_ref
    x_best = x_ref2; f_best = f_ref2;
else
    x_best = x_ref;  f_best = f_ref;
end
end

function print_best(tag, x, f_approx, params)
th = x(1); v = x(2); t1 = x(3); d12 = x(4); d23 = x(5); f1 = x(6); f2 = x(7); f3 = x(8);
z1 = max(0.0, params.Z0 - 0.5*params.g*f1*f1);
z2 = max(0.0, params.Z0 - 0.5*params.g*f2*f2);
z3 = max(0.0, params.Z0 - 0.5*params.g*f3*f3);
fprintf('%s best ≈ %.3f s | theta=%.6fdeg, v=%.6f, t1=%.6f, d12=%.6f, d23=%.6f, f1=%.6f(z1=%.3f), f2=%.6f(z2=%.3f), f3=%.6f(z3=%.3f)\n', ...
    tag, f_approx, th*180/pi, v, t1, d12, d23, f1, z1, f2, z2, f3, z3);
end

%% ================== JADE（自适应差分进化） ==================
function [pop, fit, muF, muCR, archive] = jade_init(BOUNDS, NP, obj_fun)
D = size(BOUNDS,1);
% 拉丁超立方
H = zeros(NP, D);
for j=1:D
    lo = BOUNDS(j,1); hi = BOUNDS(j,2);
    cut = linspace(0,1,NP+1);
    u = rand(1,NP);
    pts = cut(1:NP) + u .* (cut(2:end) - cut(1:NP));
    pts = pts(randperm(NP));
    H(:,j) = lo + pts*(hi-lo);
end
% wrap
for i=1:NP
    H(i,:) = wrap_bounds(H(i,:), struct('FUSE_UB',BOUNDS(8,2))); %#ok<*NASGU>
end
pop = H;
fit = zeros(NP,1);
for i=1:NP
    fit(i) = obj_fun(pop(i,:));
end
muF = 0.7; muCR = 0.6; archive = zeros(0,D);
end

function [pop, fit, muF, muCR, archive] = jade_ask(pop, fit, muF, muCR, archive, BOUNDS, obj_fun, USE_PARFOR_INNER)
[N, D] = size(pop);
p = 0.2; c = 0.1;

% 准备 p-best 索引
[~, idx_sorted] = sort(fit, 'descend');
pbest_cut = max(2, ceil(p*N));

% 生成 trial
trials = zeros(N, D);
meta   = zeros(N, 4); % [i, Fi, CRi, jrand]
A = archive;

for i=1:N
    xi = pop(i,:);
    Fi = sample_cauchy(muF, 0.1); Fi = min(Fi, 1.0);
    CRi= min(1.0, max(0.0, muCR + 0.1*randn()));
    p_idx = idx_sorted(randi(pbest_cut));
    xp = pop(p_idx,:);
    r1 = randi_except(N, [i, p_idx]); xr1 = pop(r1,:);
    if (~isempty(A)) && (rand < 0.5)
        xr2 = A(randi(size(A,1)),:);
    else
        r2 = randi_except(N, [i, p_idx, r1]); xr2 = pop(r2,:);
    end
    vi = xi + Fi*(xp - xi) + Fi*(xr1 - xr2);
    ui = xi;
    jrand = randi(D);
    for j=1:D
        if (rand < CRi) || (j==jrand), ui(j) = vi(j); end
    end
    ui = wrap_bounds(ui, struct('FUSE_UB',BOUNDS(8,2)));
    ui = clamp_bounds(ui, BOUNDS);
    trials(i,:) = ui;
    meta(i,:) = [i, Fi, CRi, jrand];
end

% 评估
fvals = zeros(N,1);
if USE_PARFOR_INNER && ~isempty(gcp('nocreate'))
    parfor i=1:N
        fvals(i) = obj_fun(trials(i,:));
    end
else
    for i=1:N
        fvals(i) = obj_fun(trials(i,:));
    end
end

% 选择 + 统计
F_list = []; CR_list = [];
new_pop = pop; new_fit = fit;
for k=1:N
    i   = meta(k,1);
    Fi  = meta(k,2);
    CRi = meta(k,3);
    ui  = trials(k,:);
    fu  = fvals(k);
    if fu >= fit(i)
        new_pop(i,:) = ui; new_fit(i) = fu;
        archive(end+1,:) = pop(i,:); %#ok<AGROW>
        F_list(end+1) = Fi; CR_list(end+1) = CRi; %#ok<AGROW>
    end
end
pop = new_pop; fit = new_fit;

% archive 裁剪
if size(archive,1) > N
    archive = archive(randperm(size(archive,1), N), :);
end

% 更新 muF, muCR
if ~isempty(F_list)
    F_arr = F_list(:);
    muF_new = sum(F_arr.^2) / max(sum(F_arr), eps);
    muF = (1 - c)*muF + c*muF_new;
    muCR = (1 - c)*muCR + c*mean(CR_list);
end
end

function Fi = sample_cauchy(mu, scale)
% 位置-尺度柯西
Fi = -1;
while Fi <= 0
    Fi = mu + scale * tan(pi*(rand - 0.5));
end
end

function r = randi_except(n, exclude)
cand = randi(n);
while any(cand == exclude)
    cand = randi(n);
end
r = cand;
end

function x = wrap_bounds(x, params)
% 角度环绕到[-pi,pi]；fuse ≤ FUSE_UB
% 速度/时间之类不在此处硬夹，留给 clamp_bounds
% x: 1x8 [theta, v, t1, d12, d23, f1, f2, f3]
% theta
while x(1) < -pi, x(1) = x(1) + 2*pi; end
while x(1) >  pi, x(1) = x(1) - 2*pi; end
% fuse
for k=6:8
    x(k) = min(params.FUSE_UB, max(0.05, x(k)));
end
end

function x = clamp_bounds(x, BOUNDS)
for j=1:numel(x)
    x(j) = min(BOUNDS(j,2), max(BOUNDS(j,1), x(j)));
end
end
