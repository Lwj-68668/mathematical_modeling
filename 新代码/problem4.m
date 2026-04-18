function result = solve_problem4_singlefile()
% solve_problem4_singlefile
% Problem 4: D1, D2, D3 → L1; one smoke grenade per drone (total 3)
% High-fidelity volumetric occlusion (16 face samples), global optimization
% (JADE + multi-restart + annealed local polishing + phased constructive seeds),
% Excel export "result2.xlsx".
%
% Usage:
%   >> parpool('threads');   % optional
%   >> result = solve_problem4_singlefile();

%% ========= Global / Solver configuration =========
USE_PARFOR_POINTS  = true;   % 16-point face occlusion: parallel over points
USE_PARFOR_INNER   = true;   % <<< 强化：进化代内并行评估（若可用）
USE_PARFOR_RESTART = true;   % Parallel multi-restarts

% Evolution & polishing (强化全局搜索力度；不改目标/模型)
OPT_RESTARTS = 8;    % <<< 从 4 提升到 8
OPT_GENS     = 420;  % <<< 从 240 提升到 420
OPT_POP      = 180;  % <<< 从 140 提升到 180

% Physics constants (identical to original)
g        = 9.8;
R        = 10.0;   % smoke sphere effective radius (m)
SINK_V   = 3.0;    % smoke descent speed (m/s)
ACTIVE_S = 20.0;   % max active time after activation (s)

% Laser L1 kinematics
L1_0     = [20000.0, 0.0, 2000.0];
SPEED_L  = 300.0;
U_L      = -L1_0 / norm(L1_0);

% Ice sculpture cylinder
CYL_R          = 7.0;
CYL_Z_MIN      = 0.0;
CYL_Z_MAX      = 10.0;
CYL_CENTER_XY  = [0.0, 200.0];

% Drones (Problem 4 uses D1, D2, D3 only; one grenade each)
D = struct([]);
D(1).name = 'D1'; D(1).XY0 = [17800.0,    0.0]; D(1).Z0 = 1800.0;
D(2).name = 'D2'; D(2).XY0 = [12000.0, 1400.0]; D(2).Z0 = 1400.0;
D(3).name = 'D3'; D(3).XY0 = [ 6000.0,-3000.0]; D(3).Z0 =  700.0;

% Per-drone fuse limits (must activate before reaching ground)
for i=1:3
    D(i).T_FUSE_MAX = sqrt(2*D(i).Z0/g) - 1e-6;
    D(i).FUSE_UB    = D(i).T_FUSE_MAX - 1e-4;  % numeric safety
end

% Time steps
DT_EVAL   = 0.015;  % <<< 优化阶段更细，帮助搜索；不改变模型
DT_EXPORT = 0.001;  % final export (1 ms)

% Cylinder face samples (top+bottom), 8 each → 16 samples
CYL_FACE_PTS = cylinder_face_samples(8, CYL_CENTER_XY, CYL_R, CYL_Z_MIN, CYL_Z_MAX);

% Pack shared params
params = struct('g',g,'R',R,'SINK_V',SINK_V,'ACTIVE_S',ACTIVE_S, ...
    'L1_0',L1_0,'SPEED_L',SPEED_L,'U_L',U_L, ...
    'CYL_R',CYL_R,'CYL_Z_MIN',CYL_Z_MIN,'CYL_Z_MAX',CYL_Z_MAX,'CYL_CENTER_XY',CYL_CENTER_XY, ...
    'DT_EVAL',DT_EVAL,'DT_EXPORT',DT_EXPORT, ...
    'CYL_FACE_PTS',CYL_FACE_PTS, 'USE_PARFOR_POINTS',USE_PARFOR_POINTS);

%% ========= 12D decision vector & bounds =========
% Order per drone i=1..3: [theta_i, v_i, tdrop_i, fuse_i]  (×3) → 12D
% theta in [-pi, pi], v in [70, 140], tdrop in [0, 65], fuse in [0.05, FUSE_UB_i]
BOUNDS12 = zeros(12,2);
for i=1:3
    idx = 4*(i-1);
    BOUNDS12(idx+1,:) = [-pi,  +pi];
    BOUNDS12(idx+2,:) = [ 70,  140];
    BOUNDS12(idx+3,:) = [  0,   65];
    BOUNDS12(idx+4,:) = [0.05,  D(i).FUSE_UB];
end

%% ========= Parallel pool (optional) =========
if (USE_PARFOR_RESTART || USE_PARFOR_INNER || USE_PARFOR_POINTS) && isempty(gcp('nocreate'))
    try
        parpool('threads');
    catch
        % non-fatal
    end
end

%% ========= Multi-restart global optimization =========
resultsX = cell(OPT_RESTARTS,1);
resultsF = zeros(OPT_RESTARTS,1);

if USE_PARFOR_RESTART
    parfor r = 1:OPT_RESTARTS
        [xr, fr] = run_one_restart_12D(r, BOUNDS12, D, params, OPT_POP, OPT_GENS, USE_PARFOR_INNER);
        resultsX{r} = xr; resultsF(r) = fr;
    end
else
    for r = 1:OPT_RESTARTS
        [xr, fr] = run_one_restart_12D(r, BOUNDS12, D, params, OPT_POP, OPT_GENS, USE_PARFOR_INNER);
        resultsX{r} = xr; resultsF(r) = fr;
    end
end

[bestF, idx] = max(resultsF);
BEST_X = resultsX{idx};
fprintf('[Final-12D] union ≈ %.3f s\n', bestF);

%% ========= 1 ms re-evaluation & export =========
% Unpack best 12D into per-drone scalars
[th1,v1,td1,f1, th2,v2,td2,f2, th3,v3,td3,f3] = unpack12(BEST_X);

% Per-drone refined intervals (1 ms)
[~, iv1] = blocking_time_single_drone(D(1), th1, v1, td1, f1, params, DT_EXPORT);
[~, iv2] = blocking_time_single_drone(D(2), th2, v2, td2, f2, params, DT_EXPORT);
[~, iv3] = blocking_time_single_drone(D(3), th3, v3, td3, f3, params, DT_EXPORT);
union = merge_intervals({iv1, iv2, iv3});
total_union = sum(union(:,2) - union(:,1));

% Activation z
z1 = max(0.0, D(1).Z0 - 0.5*params.g*f1^2);
z2 = max(0.0, D(2).Z0 - 0.5*params.g*f2^2);
z3 = max(0.0, D(3).Z0 - 0.5*params.g*f3^2);

% Activation times
tact1 = td1 + f1; tact2 = td2 + f2; tact3 = td3 + f3;

% Headings (unit vectors)
u1 = [cos(th1), sin(th1)];
u2 = [cos(th2), sin(th2)];
u3 = [cos(th3), sin(th3)];

% Drop & activation coordinates
P_drop = [ D(1).XY0 + v1*td1*u1, D(1).Z0; ...
           D(2).XY0 + v2*td2*u2, D(2).Z0; ...
           D(3).XY0 + v3*td3*u3, D(3).Z0 ];
P_act  = [ D(1).XY0 + v1*(tact1)*u1, z1; ...
           D(2).XY0 + v2*(tact2)*u2, z2; ...
           D(3).XY0 + v3*(tact3)*u3, z3 ];

% Per-grenade durations
dur1 = sum(iv1(:,2)-iv1(:,1),'omitnan'); if isnan(dur1), dur1 = 0; end
dur2 = sum(iv2(:,2)-iv2(:,1),'omitnan'); if isnan(dur2), dur2 = 0; end
dur3 = sum(iv3(:,2)-iv3(:,1),'omitnan'); if isnan(dur3), dur3 = 0; end

% Headings in degrees (0~360, CCW from +x)
th1_deg_360 = mod(th1*180/pi, 360.0);
th2_deg_360 = mod(th2*180/pi, 360.0);
th3_deg_360 = mod(th3*180/pi, 360.0);

% ===== Main table: result2.xlsx =====
headers = { ...
    'UAV ID', 'UAV Flight Direction(°)', 'UAV Flight Speed (m/s)', ...
    'x-coordinate of Flare Deployment Point (m)', ...
    'y-coordinate of Flare Deployment Point (m)', ...
    'z-coordinate of Flare Deployment Point (m)', ...
    'x-coordinate of Flare Detonation Point (m)', ...
    'y-coordinate of Flare Detonation Point (m)', ...
    'z-coordinate of Flare Detonation Point (m)', ...
    'Effective Obscuration Duration (s)'};
rows = { ...
    D(1).name, th1_deg_360, v1, P_drop(1,1), P_drop(1,2), P_drop(1,3), P_act(1,1), P_act(1,2), P_act(1,3), dur1; ...
    D(2).name, th2_deg_360, v2, P_drop(2,1), P_drop(2,2), P_drop(2,3), P_act(2,1), P_act(2,2), P_act(2,3), dur2; ...
    D(3).name, th3_deg_360, v3, P_drop(3,1), P_drop(3,2), P_drop(3,3), P_act(3,1), P_act(3,2), P_act(3,3), dur3};
writecell([headers; rows], 'result2.xlsx', 'Sheet','Table');

% ===== Plan sheet (all variables, timings, z_act, stop times, totals) =====
plan_tbl = table( ...
    th1, th1*180/pi, th1_deg_360, v1, td1, f1, tact1, tact1 + min(params.ACTIVE_S, z1/params.SINK_V), z1, dur1, ...
    th2, th2*180/pi, th2_deg_360, v2, td2, f2, tact2, tact2 + min(params.ACTIVE_S, z2/params.SINK_V), z2, dur2, ...
    th3, th3*180/pi, th3_deg_360, v3, td3, f3, tact3, tact3 + min(params.ACTIVE_S, z3/params.SINK_V), z3, dur3, ...
    total_union, ...
    'VariableNames', { ...
        'th1_rad','th1_deg','th1_deg_360','v1','td1','f1','tact1','tstop1','zact1','G1_duration', ...
        'th2_rad','th2_deg','th2_deg_360','v2','td2','f2','tact2','tstop2','zact2','G2_duration', ...
        'th3_rad','th3_deg','th3_deg_360','v3','td3','f3','tact3','tstop3','zact3','G3_duration', ...
        'total_union_s'});
writetable(plan_tbl, 'result2.xlsx', 'Sheet','Plan', 'WriteMode','overwritesheet');

% ===== Drone 1~3 coordinates sheet =====
g_tbl = table(P_drop(:,1),P_drop(:,2),P_drop(:,3), P_act(:,1),P_act(:,2),P_act(:,3), ...
    'VariableNames', {'drop_x','drop_y','drop_z','act_x','act_y','act_z'});
writetable(g_tbl, 'result2.xlsx', 'Sheet','Drone 1~3', 'WriteMode','overwritesheet');

% ===== Interval sheets =====
write_interval_sheet(iv1, 'D1_intervals');
write_interval_sheet(iv2, 'D2_intervals');
write_interval_sheet(iv3, 'D3_intervals');
write_interval_sheet(union, 'Union');

% Console summary (human-readable)
print_best_12D('[Final-12D]', BEST_X, total_union, D, params);

% Return struct
result = struct('x',BEST_X,'total_union',total_union,'iv1',iv1,'iv2',iv2,'iv3',iv3,'union',union);
end

%% ================== Utilities: intervals export ==================
function write_interval_sheet(ivs, sheetname)
if isempty(ivs)
    T = table([],[],[], 'VariableNames',{'start_s','end_s','duration_s'});
else
    T = table(ivs(:,1),ivs(:,2),ivs(:,2)-ivs(:,1), 'VariableNames',{'start_s','end_s','duration_s'});
end
writetable(T, 'result2.xlsx', 'Sheet',sheetname, 'WriteMode','overwritesheet');
end

%% ================== Geometry & kinematics ==================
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

function Sstar = closest_point_on_cylinder(P, params)
% Nearest point on closed cylinder (side + top + bottom), used for constructive seeding
x = P(1); y = P(2); z = P(3);
wx = x - params.CYL_CENTER_XY(1); wy = y - params.CYL_CENTER_XY(2);
rxy = hypot(wx, wy);

% side
if rxy < 1e-12
    lat_x = params.CYL_CENTER_XY(1) + params.CYL_R;
    lat_y = params.CYL_CENTER_XY(2);
else
    lat_x = params.CYL_CENTER_XY(1) + (wx/rxy)*params.CYL_R;
    lat_y = params.CYL_CENTER_XY(2) + (wy/rxy)*params.CYL_R;
end
lat_z = min(params.CYL_Z_MAX, max(params.CYL_Z_MIN, z));
P_lat = [lat_x, lat_y, lat_z];

% top/bottom vertical projection (clamped to rim)
if rxy <= params.CYL_R
    top_x = x; top_y = y;
else
    top_x = params.CYL_CENTER_XY(1) + (wx/rxy)*params.CYL_R;
    top_y = params.CYL_CENTER_XY(2) + (wy/rxy)*params.CYL_R;
end
P_top = [top_x, top_y, params.CYL_Z_MAX];
P_bot = [top_x, top_y, params.CYL_Z_MIN];

% choose nearest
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

%% ================== Occlusion model (16-point volumetric; 模型未改) ==================
function vals = occlusion_margin_vec(ts, P_act_xy, z_act, t_act, params)
% f(t) = max_k distance(P(t), segment[L1(t)→S_k]) - R
% (Require smoke center within R of EVERY sampled ray to ensure full-volume shielding)
T = numel(ts);
L = L1_pos(ts, params); % T x 3
P = [ P_act_xy(1)*ones(T,1), ...
      P_act_xy(2)*ones(T,1), ...
      z_act - params.SINK_V*(ts(:)-t_act) ];

K = size(params.CYL_FACE_PTS,1);
dmax = -inf(T,1);

if params.USE_PARFOR_POINTS
    D = -inf(T,K);
    parfor k = 1:K
        S = params.CYL_FACE_PTS(k,:);
        AB = bsxfun(@minus, S, L);   % T x 3
        AP = P - L;                  % T x 3
        ab2 = sum(AB.^2, 2);
        dotp = sum(AP.*AB, 2);
        tau  = max(0, min(1, dotp ./ max(ab2, eps)));
        closest = L + AB.*tau;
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
        tau  = max(0, min(1, dotp ./ max(ab2, eps)));
        closest = L + AB.*tau;
        d = sqrt(sum((P - closest).^2, 2));
        dmax = max(dmax, d);
    end
end

vals = dmax - params.R;
end

function [intervals] = single_smoke_intervals_drone(Di, theta, v, t_drop, t_fuse, params, dt)
% Event-driven detection + bisection refinement
if ~(v>=70 && v<=140) || t_drop<0 || ~(t_fuse>=0 && t_fuse<=Di.T_FUSE_MAX)
    intervals = zeros(0,2); return;
end
t_act = t_drop + t_fuse;
z_act = Di.Z0 - 0.5*params.g*(t_fuse^2);
if z_act <= 1e-9, intervals = zeros(0,2); return; end

u = [cos(theta), sin(theta)];
P_act_xy = Di.XY0 + v*t_act*u;

t_end = t_act + min(params.ACTIVE_S, z_act/params.SINK_V);
if t_end <= t_act
    intervals = zeros(0,2); return;
end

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

% Filter tiny fragments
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

function [total, ivs] = blocking_time_single_drone(Di, theta, v, t_drop, t_fuse, params, dt)
ivs = single_smoke_intervals_drone(Di, theta, v, t_drop, t_fuse, params, dt);
if isempty(ivs), total = 0.0; return; end
total = sum(ivs(:,2) - ivs(:,1));
end

function iv = merge_intervals(list_of_ivs)
arr = [];
for i=1:numel(list_of_ivs)
    A = list_of_ivs{i};
    if ~isempty(A), arr = [arr; A]; %#ok<AGROW>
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

%% ================== Objective (12D) ==================
function val = objective_12D(x, D, params, dt)
% x: [th1 v1 td1 f1 th2 v2 td2 f2 th3 v3 td3 f3]
[th1,v1,td1,f1, th2,v2,td2,f2, th3,v3,td3,f3] = unpack12(x);

% Validate simple physics guards early
if ~isfinite(v1) || ~isfinite(v2) || ~isfinite(v3), val = 0; return; end

iv1 = single_smoke_intervals_drone(D(1), th1, v1, td1, f1, params, dt);
iv2 = single_smoke_intervals_drone(D(2), th2, v2, td2, f2, params, dt);
iv3 = single_smoke_intervals_drone(D(3), th3, v3, td3, f3, params, dt);
U = merge_intervals({iv1, iv2, iv3});
if isempty(U), val = 0.0; else, val = sum(U(:,2) - U(:,1)); end
end

function [th1,v1,td1,f1, th2,v2,td2,f2, th3,v3,td3,f3] = unpack12(x)
th1 = x(1); v1 = x(2); td1 = x(3); f1 = x(4);
th2 = x(5); v2 = x(6); td2 = x(7); f2 = x(8);
th3 = x(9); v3 = x(10); td3 = x(11); f3 = x(12);
end

%% ================== Constructive seeds (robust; 仅用于播种，模型未改) ==================
function [cand] = seed_list_single_robust(Di, params)
% 为单架无人机生成一组“鲁棒”候选种子：
% 思路：给定 t_act 和 fuse => z_act；
% 取所有圆柱 16 采样点 S_k，计算 L(t_act)→S_k 与 z=z_act 平面的交点 Q_k，
% 其 XY 平均（或几何中位）作为近似“Chebyshev 中心”的 P_xy；
% 由此反推所需速度/航向与 t_drop，并直接用单架目标函数评估持续时长。
%
% 返回 cand: [theta, v, t_drop, fuse, t_act, z_act, duration]，按 duration 降序。

t_grid  = linspace(5.5, 70.0, 220);
% fuse 网格覆盖短/中/长（受每机 Z0 限制）
f1 = linspace(0.30, min(4.0, Di.FUSE_UB), 10);
f2 = linspace(min(4.2,Di.FUSE_UB*0.95), min(10.0, Di.FUSE_UB), 8);
f3 = linspace(min(10.5,Di.FUSE_UB), min(18.0, Di.FUSE_UB), 6);
fuse_list = unique([f1, f2, f3]);

rows = [];
for t_act = t_grid
    L = L1_pos(t_act, params);
    for t_fuse = fuse_list
        if t_fuse > Di.T_FUSE_MAX, continue; end
        z_act = Di.Z0 - 0.5*params.g*(t_fuse^2);
        if z_act <= 0, continue; end

        % 计算与平面 z=z_act 的交点集合 Q_k
        Qxy = intersections_xy_all(L, z_act, params.CYL_FACE_PTS);
        if isempty(Qxy), continue; end

        % 用均值作为鲁棒近似中心（几何中位更稳，但均值已足够做播种）
        Pxy = mean(Qxy,1);

        delta = Pxy - Di.XY0;
        dist  = hypot(delta(1), delta(2));
        v_req = dist / t_act;
        if v_req < 70 || v_req > 140, continue; end

        theta  = atan2(delta(2), delta(1));
        t_drop = t_act - t_fuse;
        [dur, ~] = blocking_time_single_drone(Di, theta, v_req, t_drop, t_fuse, params, params.DT_EVAL);
        if dur > 0
            rows(end+1,:) = [theta, v_req, t_drop, t_fuse, t_act, z_act, dur]; %#ok<AGROW>
        end
    end
end

if isempty(rows)
    % 退化回原简易 seed（朝原点）
    theta = atan2(0 - Di.XY0(2), 0 - Di.XY0(1));
    v = 120.0; t_drop = 2.0; fu = min(1.0, Di.FUSE_UB);
    [dur,~] = blocking_time_single_drone(Di, theta, v, t_drop, fu, params, params.DT_EVAL);
    cand = [theta, v, t_drop, fu, t_drop+fu, max(0.0,Di.Z0-0.5*params.g*fu*fu), dur];
else
    % 先按持续时长排序，再做时间去重（保障多峰分布）
    rows = sortrows(rows, [-7, 5]); % duration desc, then t_act asc
    % 时间与位置轻度去重，避免同峰重复
    keep = true(size(rows,1),1);
    last_t = -inf; last_theta = 1e9; last_v = 1e9;
    for i=1:size(rows,1)
        if rows(i,5) - last_t < 0.35 && abs(rows(i,1)-last_theta) < 1e-3 && abs(rows(i,2)-last_v) < 1e-2
            keep(i) = false;
        else
            last_t = rows(i,5); last_theta = rows(i,1); last_v = rows(i,2);
        end
    end
    cand = rows(keep,:);
    % 取前 64 个即可作为候选库
    if size(cand,1) > 64, cand = cand(1:64,:); end
end
end

function Qxy = intersections_xy_all(L, z_act, CYL_FACE_PTS)
% 计算所有线段 L→S_k 与平面 z=z_act 的交点（若落在线段内 0≤s≤1）
K = size(CYL_FACE_PTS,1);
acc = zeros(K,2); m = 0;
for k=1:K
    S = CYL_FACE_PTS(k,:);
    dz = (S(3) - L(3));
    if abs(dz) < 1e-9, continue; end
    s = (z_act - L(3)) / dz;
    if s < 0 || s > 1, continue; end
    Q = L + s*(S - L);
    m = m + 1; acc(m,:) = Q(1:2);
end
if m==0
    Qxy = [];
else
    Qxy = acc(1:m,:);
end
end

function [theta, v, t_drop, fu] = seed_single_constructive(Di, params)
% 保留原单点 seed 用于兜底（供其它函数调用时需要）
best_total = -inf; best = [];
t_grid = linspace(6.0, 70.0, 64);
fuse_list = [0.3, 0.5, 0.8, 1.2, 1.8, 2.5, 3.5, 5.0, 7.0, 10.0, 14.0, 16.0, 18.0];
for t_act = t_grid
    L = L1_pos(t_act, params);
    S_star = closest_point_on_cylinder(L, params);
    A = L; B = S_star; dz = B(3) - A(3);
    for t_fuse = fuse_list
        if t_fuse > Di.T_FUSE_MAX, continue; end
        z_act = Di.Z0 - 0.5*params.g*(t_fuse^2);
        if z_act <= 0, continue; end
        if abs(dz) < 1e-9, continue; end
        s = (z_act - A(3)) / dz;
        if s < 0 || s > 1, continue; end
        Q = A + s*(B - A);
        Pxy = Q(1:2);
        delta = Pxy - Di.XY0;
        dist  = norm(delta);
        if t_act <= 0, continue; end
        v_req = dist / t_act;
        if v_req>=70 && v_req<=140
            theta_c = atan2(delta(2), delta(1));
            t_drop_c = t_act - t_fuse;
            total = objective_12D([theta_c, v_req, t_drop_c, t_fuse, ...
                                   theta_c, 70, 65, 0.05, ...
                                   theta_c, 70, 65, 0.05], ...
                                   repmat(Di,1,3), params, 0.02);
            if total > best_total
                best_total = total;
                best = [theta_c, v_req, t_drop_c, t_fuse];
            end
        end
    end
end
if isempty(best)
    theta = atan2(0 - Di.XY0(2), 0 - Di.XY0(1)); % toward origin fallback
    v = 120.0; t_drop = 2.0; fu = min(1.0, Di.FUSE_UB);
else
    theta = best(1); v = best(2); t_drop = best(3); fu = best(4);
end
end

%% ================== Local polishing (12D) ==================
function [x_best, f_best] = local_refine_12D(x0, D, params, dt, iters, sigma, seed)
if nargin<5 || isempty(iters), iters = 560; end % <<< 从 320 提升到 560
if nargin<6 || isempty(sigma)
    sigma = [0.01, 0.8, 0.4, 0.15,  0.01,0.8,0.4,0.15,  0.01,0.8,0.4,0.15];
end
if nargin<7, seed = 777; end
rng(seed);
x_best = wrap_bounds_12D(x0, D);
f_best = objective_12D(x_best, D, params, dt);
T = 0.25;
for it=1:iters
    cand = x_best + sigma .* randn(1,12);
    cand = wrap_bounds_12D(cand, D);
    cand = clamp_bounds(cand, build_bounds_12D(D));
    f_cand = objective_12D(cand, D, params, dt);
    if (f_cand > f_best) || (rand < exp((f_cand - f_best)/max(1e-9, T)))
        x_best = cand; f_best = f_cand;
    end
    T = T*0.996; sigma = sigma*0.997;
end

% <<< 新增：坐标式相位抛光（仅对 t_drop / fuse 做微步进微调；不改目标）
x_best = phase_polish_12D(x_best, D, params, dt);
f_best = objective_12D(x_best, D, params, dt);
end

function B = build_bounds_12D(D)
B = zeros(12,2);
for i=1:3
    idx = 4*(i-1);
    B(idx+1,:) = [-pi,  +pi];
    B(idx+2,:) = [ 70,  140];
    B(idx+3,:) = [  0,   65];
    B(idx+4,:) = [0.05,  D(i).FUSE_UB];
end
end

%% ================== Restart driver (JADE + polished + phased seeds) ==================
function [x_best, f_best] = run_one_restart_12D(seed_base, BOUNDS12, D, params, POP, GENS, USE_PARFOR_INNER)
obj_fun = @(x) objective_12D(x, D, params, params.DT_EVAL);

% === Robust phased seeds ===
C1 = seed_list_single_robust(D(1), params);
C2 = seed_list_single_robust(D(2), params);
C3 = seed_list_single_robust(D(3), params);

if size(C1,1)<1 || size(C2,1)<1 || size(C3,1)<1
    % 后备：沿用旧的单种子 + 简单相位平移
    [th1,v1,td1,f1] = seed_single_constructive(D(1), params);
    [th2,v2,td2,f2] = seed_single_constructive(D(2), params);
    [th3,v3,td3,f3] = seed_single_constructive(D(3), params);
    seedA = [th1,v1,td1,min(f1,D(1).FUSE_UB), ...
             th2,v2,td2,min(f2,D(2).FUSE_UB), ...
             th3,v3,td3,min(f3,D(3).FUSE_UB)];
    seedB = seedA; seedB([3,7,11]) = seedB([3,7,11]) + [ 2.0,  5.0,  8.0];
    seedC = seedA; seedC([3,7,11]) = max(0, seedC([3,7,11]) - [ 4.0,  1.5,  0.5]);
    seed_pack = [seedA; seedB; seedC];
else
    % 选三相位：早-中-晚（按 t_act 四分位挑选），并构造多组微扰种子
    idx1 = max(1, round(size(C1,1)*0.20));
    idx2 = max(1, round(size(C2,1)*0.50));
    idx3 = max(1, round(size(C3,1)*0.80));
    s1 = C1(idx1, 1:4); s2 = C2(idx2, 1:4); s3 = C3(idx3, 1:4);
    seedA = [s1, s2, s3];

    % 另外从每个候选库里拿“时长前列但时间互相错开”的几组
    S1 = C1(1:min(6,size(C1,1)), 1:4);
    S2 = C2(1:min(6,size(C2,1)), 1:4);
    S3 = C3(1:min(6,size(C3,1)), 1:4);

    seed_pack = seedA;
    for i=1:size(S1,1)
        for j=1:size(S2,1)
            for k=1:size(S3,1)
                seed_pack(end+1,:) = [S1(i,:), S2(j,:), S3(k,:)]; %#ok<AGROW>
                if size(seed_pack,1) >= 24, break; end
            end
            if size(seed_pack,1) >= 24, break; end
        end
        if size(seed_pack,1) >= 24, break; end
    end
end

% === Initialize JADE ===
rng(1000 + seed_base);
[pop, fit, muF, muCR, archive] = jade_init(BOUNDS12, POP, obj_fun);

% 注入播种（覆盖前若干个个体）
nInject = min(size(seed_pack,1), min(20, POP));
for ii=1:nInject
    pop(ii,:) = clamp_bounds(seed_pack(ii,:), BOUNDS12);
    fit(ii)   = obj_fun(pop(ii,:));
end

last_best = max(fit);
stagn = 0;

for g=1:GENS
    [pop, fit, muF, muCR, archive] = jade_ask(pop, fit, muF, muCR, archive, BOUNDS12, obj_fun, USE_PARFOR_INNER);
    [cur_best, ib] = max(fit); cur_x = pop(ib,:);
    if mod(g,40)==0
        print_best_12D(sprintf('[Restart %d] Gen %d/%d', seed_base, g, GENS), cur_x, cur_best, D, params);
    end

    % 简单停滞检测 + 注入相位扰动（仅修改 t_drop/fuse，模型不变）
    if cur_best <= last_best + 1e-6
        stagn = stagn + 1;
    else
        stagn = 0;
    end
    last_best = cur_best;

    if (stagn >= 60 && g > 120)
        % 在当前最优邻域注入若干微扰个体（t_drop±，fuse±）
        injN = min(12, POP);
        base = cur_x;
        for m=1:injN
            y = base;
            for d=0:2
                td_idx = 3 + 4*d;  f_idx = 4 + 4*d;
                y(td_idx) = y(td_idx) + (-1 + 2*rand()) * 1.2;
                y(f_idx)  = min(y(f_idx) + (-1 + 2*rand()) * 0.6, (BOUNDS12(f_idx,2)));
                y(td_idx) = min(max(y(td_idx), BOUNDS12(td_idx,1)), BOUNDS12(td_idx,2));
                y(f_idx)  = min(max(y(f_idx),  BOUNDS12(f_idx,1)),  BOUNDS12(f_idx,2));
            end
            pop(randi(POP),:) = y;
        end
        stagn = 0;
    end
end

[~, ib] = max(fit);
x_r = pop(ib,:); f_r = fit(ib);
print_best_12D(sprintf('[Restart %d] EA result', seed_base), x_r, f_r, D, params);

% Polishing (annealed local search + coordinate phase polish)
[x_ref, f_ref] = local_refine_12D(x_r, D, params, params.DT_EVAL, 560, [], 2000+seed_base);
print_best_12D(sprintf('[Restart %d] Refined-12D', seed_base), x_ref, f_ref, D, params);

x_best = x_ref; f_best = f_ref;
end

function print_best_12D(tag, x, f_approx, D, params)
[th1,v1,td1,f1, th2,v2,td2,f2, th3,v3,td3,f3] = unpack12(x);
z1 = max(0.0, D(1).Z0 - 0.5*params.g*f1*f1);
z2 = max(0.0, D(2).Z0 - 0.5*params.g*f2*f2);
z3 = max(0.0, D(3).Z0 - 0.5*params.g*f3*f3);
fprintf('%s best ≈ %.3f s\n  D1: th=%.3fdeg v=%.3f td=%.3f f=%.3f (z=%.2f)\n  D2: th=%.3fdeg v=%.3f td=%.3f f=%.3f (z=%.2f)\n  D3: th=%.3fdeg v=%.3f td=%.3f f=%.3f (z=%.2f)\n', ...
    tag, f_approx, ...
    th1*180/pi, v1, td1, f1, z1, ...
    th2*180/pi, v2, td2, f2, z2, ...
    th3*180/pi, v3, td3, f3, z3);
end

%% ================== JADE (adaptive differential evolution) ==================
function [pop, fit, muF, muCR, archive] = jade_init(BOUNDS, NP, obj_fun)
D = size(BOUNDS,1);
% Latin Hypercube
H = zeros(NP, D);
for j=1:D
    lo = BOUNDS(j,1); hi = BOUNDS(j,2);
    cut = linspace(0,1,NP+1);
    u = rand(1,NP);
    pts = cut(1:NP) + u .* (cut(2:end) - cut(1:NP));
    pts = pts(randperm(NP));
    H(:,j) = lo + pts*(hi-lo);
end
% wrap periodic angles and clamp fuses
for i=1:NP
    H(i,:) = wrap_bounds_12D(H(i,:), build_dummy_D_from_bounds(BOUNDS));
end
pop = H;
fit = zeros(NP,1);
if isempty(gcp('nocreate'))
    for i=1:NP, fit(i) = obj_fun(pop(i,:)); end
else
    parfor i=1:NP, fit(i) = obj_fun(pop(i,:)); end
end
muF = 0.7; muCR = 0.6;
archive = zeros(0,D);
end

function [pop, fit, muF, muCR, archive] = jade_ask(pop, fit, muF, muCR, archive, BOUNDS, obj_fun, USE_PARFOR_INNER)
[N, D] = size(pop);
p = 0.2; c = 0.1;

[~, idx_sorted] = sort(fit, 'descend');
pbest_cut = max(2, ceil(p*N));

trials = zeros(N, D);
meta   = zeros(N, 4); % [i, Fi, CRi, jrand]
A = archive;

for i=1:N
    xi = pop(i,:);
    Fi  = sample_cauchy(muF, 0.1); Fi = min(Fi, 1.0);
    CRi = min(1.0, max(0.0, muCR + 0.1*randn()));
    p_idx = idx_sorted(randi(pbest_cut));
    xp  = pop(p_idx,:);
    r1  = randi_except(N, [i, p_idx]); xr1 = pop(r1,:);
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
    ui = wrap_bounds_12D(ui, build_dummy_D_from_bounds(BOUNDS));
    ui = clamp_bounds(ui, BOUNDS);
    trials(i,:) = ui;
    meta(i,:) = [i, Fi, CRi, jrand];
end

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
        F_list(end+1)  = Fi; %#ok<AGROW>
        CR_list(end+1) = CRi; %#ok<AGROW>
    end
end
pop = new_pop; fit = new_fit;

if size(archive,1) > N
    archive = archive(randperm(size(archive,1), N), :);
end

if ~isempty(F_list)
    F_arr = F_list(:);
    muF_new = sum(F_arr.^2) / max(sum(F_arr), eps);
    muF = (1 - c)*muF + c*muF_new;
    muCR = (1 - c)*muCR + c*mean(CR_list);
end
end

function Fi = sample_cauchy(mu, scale)
Fi = -1;
while Fi <= 0
    Fi = mu + scale * tan(pi*(rand - 0.5));
end
end

function r = randi_except(n, exclude)
cand = randi(n);
while any(cand == exclude), cand = randi(n); end
r = cand;
end

%% ================== Bounds & wrapping ==================
function x = wrap_bounds_12D(x, D_like)
% Wrap three angle variables to [-pi, pi] and cap fuses per drone
for i=1:3
    b = 4*(i-1);
    % theta
    while x(b+1) < -pi, x(b+1) = x(b+1) + 2*pi; end
    while x(b+1) >  pi, x(b+1) = x(b+1) - 2*pi; end
    % fuse
    x(b+4) = min(D_like(i).FUSE_UB, max(0.05, x(b+4)));
end
end

function x = clamp_bounds(x, BOUNDS)
for j=1:numel(x)
    x(j) = min(BOUNDS(j,2), max(BOUNDS(j,1), x(j)));
end
end

function D_like = build_dummy_D_from_bounds(BOUNDS)
% Only fuse UB is needed for wrapping; infer per-drone UB from bounds
D_like = struct([]);
for i=1:3
    idx = 4*(i-1);
    D_like(i).FUSE_UB = BOUNDS(idx+4,2);
end
end

%% ================== Coordinate phase polish (微调 t_drop / fuse) ==================
function x_out = phase_polish_12D(x_in, D, params, dt)
x = x_in; fx = objective_12D(x, D, params, dt);
% 仅对每个无人机的 t_drop / fuse 做细粒度坐标搜索；角度/速度不动 → 不改模型
td_steps = [-1.5:0.25:1.5];  %#ok<NBRAK>
fu_steps = [-0.8:0.10:0.8];  %#ok<NBRAK>
for i=1:3
    b = 4*(i-1);
    td_idx = b+3; f_idx = b+4;
    base_td = x(td_idx); base_fu = x(f_idx);
    best_local = fx; best_pair = [base_td, base_fu];
    for dtd = td_steps
        td_try = base_td + dtd;
        if td_try < 0 || td_try > 65, continue; end
        for dfu = fu_steps
            fu_try = min(max(base_fu + dfu, 0.05), D(i).T_FUSE_MAX-1e-4);
            y = x; y(td_idx) = td_try; y(f_idx) = fu_try;
            fy = objective_12D(y, D, params, dt);
            if fy > best_local
                best_local = fy; best_pair = [td_try, fu_try];
            end
        end
    end
    x(td_idx) = best_pair(1); x(f_idx) = best_pair(2); fx = best_local;
end
x_out = x;
end
