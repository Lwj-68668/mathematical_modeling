function result = solve_problem5_singlefile()
% solve_problem5_singlefile
% Problem 5: All five drones (D1..D5), up to three smoke grenades per drone (max 15 total)
% Objective: Maximize the total time the ice sculpture is protected from ALL lasers (L1, L2, L3)
% simultaneously. High‑fidelity volumetric occlusion (16 face samples).
%
% Global optimization: JADE (adaptive DE) + physics‑informed constructive seeding (for each laser)
% + multi‑restart + annealed local polishing. Deterministic seeds/PRNG for reproducibility.
%
% Output: Excel workbook "result3.xlsx" with a full plan, per‑grenade details, per‑laser unions,
% and the "ALL_BLOCKED" intersection, plus console summaries.
%
% Usage:
%   >> parpool('threads');   % optional but recommended
%   >> result = solve_problem5_singlefile();

%% ========= Global / Solver configuration =========
USE_PARFOR_POINTS  = true;   % 16-point face occlusion: parallel across points
USE_PARFOR_INNER   = false;  % Evaluate EA trials in parallel (enable if you have many cores)
USE_PARFOR_RESTART = true;   % Parallel multi-restarts

% Evolution & polishing (tuned for quality on 40D)
OPT_RESTARTS = 6;     % multi-restarts for global coverage
OPT_GENS     = 360;   % generations per restart (robust)
OPT_POP      = 280;   % population size (large enough for 40D)

% Physics constants
g        = 9.8;
R        = 10.0;    % smoke sphere effective radius (m)
SINK_V   = 3.0;     % smoke descent speed (m/s)
ACTIVE_S = 20.0;    % max active time after activation (s)

% Laser kinematics (L1, L2, L3)
L0 = [ 20000.0,     0.0, 2000.0;   % L1
       19000.0,   600.0, 2100.0;   % L2
       18000.0,  -600.0, 1900.0];  % L3
SPEED_L = 300.0;
U_L = -L0 ./ vecnorm(L0,2,2);  % unit directions toward origin

% Ice sculpture cylinder
CYL_R          = 7.0;
CYL_Z_MIN      = 0.0;
CYL_Z_MAX      = 10.0;
CYL_CENTER_XY  = [0.0, 200.0];

% Drones (D1..D5), initial positions and altitudes
D = struct([]);
D(1).name = 'D1'; D(1).XY0 = [17800.0,     0.0]; D(1).Z0 = 1800.0;
D(2).name = 'D2'; D(2).XY0 = [12000.0,  1400.0]; D(2).Z0 = 1400.0;
D(3).name = 'D3'; D(3).XY0 = [ 6000.0, -3000.0]; D(3).Z0 =  700.0;
D(4).name = 'D4'; D(4).XY0 = [11000.0,  2000.0]; D(4).Z0 = 1800.0;
D(5).name = 'D5'; D(5).XY0 = [13000.0, -2000.0]; D(5).Z0 = 1300.0;

% Per‑drone fuse limits (must detonate before reaching ground)
for i=1:5
    D(i).T_FUSE_MAX = sqrt(2*D(i).Z0/g) - 1e-6;
    D(i).FUSE_UB    = D(i).T_FUSE_MAX - 1e-4;   % numeric safety
end

% Time steps
DT_EVAL   = 0.02;   % for EA evaluations (fast & accurate)
DT_EXPORT = 0.001;  % for final export (1 ms)

% Cylinder face samples (top+bottom), 8 each → 16 samples
CYL_FACE_PTS = cylinder_face_samples(8, CYL_CENTER_XY, CYL_R, CYL_Z_MIN, CYL_Z_MAX);

% Pack shared params
params = struct('g',g,'R',R,'SINK_V',SINK_V,'ACTIVE_S',ACTIVE_S, ...
    'L0',L0,'SPEED_L',SPEED_L,'U_L',U_L, ...
    'CYL_R',CYL_R,'CYL_Z_MIN',CYL_Z_MIN,'CYL_Z_MAX',CYL_Z_MAX,'CYL_CENTER_XY',CYL_CENTER_XY, ...
    'DT_EVAL',DT_EVAL,'DT_EXPORT',DT_EXPORT, ...
    'CYL_FACE_PTS',CYL_FACE_PTS, 'USE_PARFOR_POINTS',USE_PARFOR_POINTS);

%% ========= 40D decision vector & bounds =========
% For each drone i=1..5: [theta_i, v_i, (td_i1,f_i1, td_i2,f_i2, td_i3,f_i3)]
% theta in [-pi, pi], v in [70, 140], td in [0, 70], fuse in [0.05, FUSE_UB_i]
T_DROP_MAX   = 70.0;    % covers the ~67 s horizon of L1 arrival + slack
MIN_DROP_GAP = 1.0;     % ≥1 s between successive drops per drone (hard-enforced)

BOUNDS = zeros(40,2);
for i=1:5
    base = 8*(i-1);
    BOUNDS(base+1,:) = [-pi,  +pi];     % theta_i
    BOUNDS(base+2,:) = [ 70,  140];     % v_i
    for k=0:2
        BOUNDS(base+3+2*k,:) = [0.0, T_DROP_MAX];              % td_ik
        BOUNDS(base+4+2*k,:) = [0.05, D(i).FUSE_UB];           % f_ik
    end
end

params.T_DROP_MAX   = T_DROP_MAX;
params.MIN_DROP_GAP = MIN_DROP_GAP;

%% ========= Parallel pool (optional) =========
if (USE_PARFOR_RESTART || USE_PARFOR_INNER || USE_PARFOR_POINTS) && isempty(gcp('nocreate'))
    try
        parpool('threads');
    catch
        % non-fatal; continue without parallel pool
    end
end

%% ========= Multi-restart global optimization =========
resultsX = cell(OPT_RESTARTS,1);
resultsF = zeros(OPT_RESTARTS,1);

if USE_PARFOR_RESTART
    parfor r = 1:OPT_RESTARTS
        [xr, fr] = run_one_restart_40D(r, BOUNDS, D, params, OPT_POP, OPT_GENS, USE_PARFOR_INNER);
        resultsX{r} = xr; resultsF(r) = fr;
    end
else
    for r = 1:OPT_RESTARTS
        [xr, fr] = run_one_restart_40D(r, BOUNDS, D, params, OPT_POP, OPT_GENS, USE_PARFOR_INNER);
        resultsX{r} = xr; resultsF(r) = fr;
    end
end

[bestF, idx] = max(resultsF);
BEST_X = resultsX{idx};
fprintf('[Final-40D] ALL lasers blocked (intersection) ≈ %.3f s\n', bestF);

%% ========= 1 ms re-evaluation & Excel export =========
[perDrone, perGrenade] = unpack40(BEST_X, D);  %#ok<ASGLU>
[details, unions, all_blocked] = evaluate_full_plan(BEST_X, D, params, DT_EXPORT);

% ===== Main table (one row per grenade) =====
headers = { ...
    'UAV ID','Grenade #','UAV Flight Direction (deg)','UAV Flight Speed (m/s)', ...
    'Drop time t_d (s)','Fuse time t_f (s)','Activation time t_act (s)', ...
    'x of Drop (m)','y of Drop (m)','z of Drop (m)', ...
    'x of Detonation (m)','y of Detonation (m)','z of Detonation (m)', ...
    'Dur vs L1 (s)','Dur vs L2 (s)','Dur vs L3 (s)'};

rows = {};
for i=1:5
    th_deg_360 = mod(details.drone(i).theta_deg, 360.0);
    v_i = details.drone(i).v;
    for k=1:3
        gk = details.drone(i).grenade(k);
        rows(end+1,:) = {D(i).name, k, th_deg_360, v_i, ...
            gk.t_drop, gk.t_fuse, gk.t_act, ...
            gk.P_drop(1), gk.P_drop(2), gk.P_drop(3), ...
            gk.P_act(1),  gk.P_act(2),  gk.P_act(3), ...
            gk.dur_L(1),  gk.dur_L(2),  gk.dur_L(3)}; %#ok<AGROW>
    end
end
writecell([headers; rows], 'result3.xlsx', 'Sheet','Table','WriteMode','overwritesheet');

% ===== Plan sheet (per-drone summary) =====
plan_headers = {'UAV ID','theta_rad','theta_deg','theta_deg_360','v','t_d1','t_f1','t_act1','z_act1', ...
                't_d2','t_f2','t_act2','z_act2','t_d3','t_f3','t_act3','z_act3'};
plan_rows = {};
for i=1:5
    th_deg   = details.drone(i).theta_deg;
    th_deg_360 = mod(th_deg,360.0);
    v_i      = details.drone(i).v;
    z1 = details.drone(i).grenade(1).z_act;
    z2 = details.drone(i).grenade(2).z_act;
    z3 = details.drone(i).grenade(3).z_act;
    plan_rows(end+1,:) = {D(i).name, details.drone(i).theta, th_deg, th_deg_360, v_i, ...
        details.drone(i).grenade(1).t_drop, details.drone(i).grenade(1).t_fuse, details.drone(i).grenade(1).t_act, z1, ...
        details.drone(i).grenade(2).t_drop, details.drone(i).grenade(2).t_fuse, details.drone(i).grenade(2).t_act, z2, ...
        details.drone(i).grenade(3).t_drop, details.drone(i).grenade(3).t_fuse, details.drone(i).grenade(3).t_act, z3};
end
writecell([plan_headers; plan_rows], 'result3.xlsx', 'Sheet','Plan','WriteMode','overwritesheet');

% ===== Per-drone coordinates =====
for i=1:5
    T = table( ...
        [details.drone(i).grenade(1).P_drop(1); details.drone(i).grenade(2).P_drop(1); details.drone(i).grenade(3).P_drop(1)], ...
        [details.drone(i).grenade(1).P_drop(2); details.drone(i).grenade(2).P_drop(2); details.drone(i).grenade(3).P_drop(2)], ...
        [details.drone(i).grenade(1).P_drop(3); details.drone(i).grenade(2).P_drop(3); details.drone(i).grenade(3).P_drop(3)], ...
        [details.drone(i).grenade(1).P_act(1);  details.drone(i).grenade(2).P_act(1);  details.drone(i).grenade(3).P_act(1)], ...
        [details.drone(i).grenade(1).P_act(2);  details.drone(i).grenade(2).P_act(2);  details.drone(i).grenade(3).P_act(2)], ...
        [details.drone(i).grenade(1).P_act(3);  details.drone(i).grenade(2).P_act(3);  details.drone(i).grenade(3).P_act(3)], ...
        'VariableNames', {'drop_x','drop_y','drop_z','act_x','act_y','act_z'});
    writetable(T, 'result3.xlsx', 'Sheet',sprintf('%s coords',D(i).name), 'WriteMode','overwritesheet');
end

% ===== Interval sheets =====
write_interval_sheet(unions{1}, 'L1_union');
write_interval_sheet(unions{2}, 'L2_union');
write_interval_sheet(unions{3}, 'L3_union');
write_interval_sheet(all_blocked, 'ALL_BLOCKED');

% Console summary (human-readable)
print_best_40D('[Final-40D]', BEST_X, bestF, D, params);

% Return struct
result = struct('x',BEST_X,'total_all_blocked_s',bestF, ...
    'details',details,'unions',unions,'all_blocked',all_blocked);
end

%% ================== Utilities: intervals export ==================
function write_interval_sheet(ivs, sheetname)
if isempty(ivs)
    T = table([],[],[], 'VariableNames',{'start_s','end_s','duration_s'});
else
    T = table(ivs(:,1),ivs(:,2),ivs(:,2)-ivs(:,1), 'VariableNames',{'start_s','end_s','duration_s'});
end
writetable(T, 'result3.xlsx', 'Sheet',sheetname, 'WriteMode','overwritesheet');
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

function L = L_pos(laser_idx, t, params)
t = t(:);
L = params.L0(laser_idx,:) + params.SPEED_L * (t .* params.U_L(laser_idx,:));
end

function Sstar = closest_point_on_cylinder(P, params)
% Nearest point on closed cylinder (side + top + bottom)
x = P(1); y = P(2); z = P(3);
wx = x - params.CYL_CENTER_XY(1);
wy = y - params.CYL_CENTER_XY(2);
rxy = hypot(wx, wy);
% side projection
if rxy < 1e-12
    lat_x = params.CYL_CENTER_XY(1) + params.CYL_R;
    lat_y = params.CYL_CENTER_XY(2);
else
    lat_x = params.CYL_CENTER_XY(1) + (wx/rxy)*params.CYL_R;
    lat_y = params.CYL_CENTER_XY(2) + (wy/rxy)*params.CYL_R;
end
lat_z = min(params.CYL_Z_MAX, max(params.CYL_Z_MIN, z));
P_lat = [lat_x, lat_y, lat_z];
% top/bottom vertical clamp to rim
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

%% ================== Occlusion model (16-point volumetric) ==================
function vals = occlusion_margin_vec(ts, P_act_xy, z_act, t_act, laser_idx, params)
% f(t) = max_k distance(P(t), segment[ L(laser_idx, t) → S_k ]) - R
% Require the smoke center to be within R of EVERY sampled ray to ensure full-volume shielding.
T = numel(ts);
L = L_pos(laser_idx, ts, params); % T x 3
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

function intervals = single_smoke_intervals_for_laser(Di, theta, v, t_drop, t_fuse, laser_idx, params, dt)
% Returns [start, end] intervals during which this single grenade blocks the specified laser.
if ~(v>=70 && v<=140) || t_drop<0 || ~(t_fuse>=0 && t_fuse<=Di.T_FUSE_MAX)
    intervals = zeros(0,2); return;
end
% activation
t_act = t_drop + t_fuse;
z_act = Di.Z0 - 0.5*params.g*(t_fuse^2);
if z_act <= 1e-9, intervals = zeros(0,2); return; end
% smoke center XY at activation
u = [cos(theta), sin(theta)];
P_act_xy = Di.XY0 + v*t_act*u;
% effective time window
t_end = t_act + min(params.ACTIVE_S, z_act/params.SINK_V);
if t_end <= t_act
    intervals = zeros(0,2); return;
end

% time marching + event refinement
ts   = (t_act:dt:t_end).';
vals = occlusion_margin_vec(ts, P_act_xy, z_act, t_act, laser_idx, params);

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
        tc = refine_zero(t0, t1, f0, f1, P_act_xy, z_act, t_act, laser_idx, params);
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

function tc = refine_zero(t0, t1, f0, f1, P_act_xy, z_act, t_act, laser_idx, params)
a = t0; b = t1; fa = f0; fb = f1;
for k=1:25
    m = 0.5*(a + b);
    fm = occlusion_margin_vec(m, P_act_xy, z_act, t_act, laser_idx, params);
    if fa*fm <= 0
        b = m; fb = fm;
    else
        a = m; fa = fm;
    end
    if (b - a) <= 1e-3, break; end
end
tc = 0.5*(a + b);
end

%% ================== Intervals ops (union / intersection) ==================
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

function iv = intersect_two(A, B)
if isempty(A) || isempty(B), iv = zeros(0,2); return; end
i = 1; j = 1; iv = zeros(0,2);
while i<=size(A,1) && j<=size(B,1)
    s = max(A(i,1), B(j,1));
    e = min(A(i,2), B(j,2));
    if e >= s + 1e-9
        iv(end+1,:) = [s, e]; %#ok<AGROW>
    end
    if A(i,2) < B(j,2), i = i+1; else, j = j+1; end
end
end

function iv = intersect_multi(cell_list)
iv = cell_list{1};
for k=2:numel(cell_list)
    iv = intersect_two(iv, cell_list{k});
end
end

%% ================== Objective (40D) ==================
function val = objective_40D(x, D, params, dt)
% OBJECTIVE (40D)
% Decision vector per drone i = 1..5:
%   [theta_i, v_i, (td_i1, f_i1, td_i2, f_i2, td_i3, f_i3)]  → 8 vars/drone × 5 = 40D
% Goal (MODE='SUM'): maximize the sum of per-laser protected times.
%
% Dependencies (defined elsewhere in the file):
%   wrap_bounds_40D, single_smoke_intervals_for_laser, merge_intervals

% Enforce bounds, angle wrapping, and ≥1 s spacing between drops
x = wrap_bounds_40D(x, D, params);

% Collect intervals contributed by every grenade for each laser
perLaserLists = { {}, {}, {} };  % {L1 list, L2 list, L3 list}

for i = 1:5
    base  = 8*(i-1);
    theta = x(base+1);
    v     = x(base+2);
    td    = [x(base+3), x(base+5), x(base+7)];
    ff    = [x(base+4), x(base+6), x(base+8)];
    for k = 1:3
        for Lidx = 1:3
            iv = single_smoke_intervals_for_laser( ...
                    D(i), theta, v, td(k), ff(k), Lidx, params, dt);
            perLaserLists{Lidx}{end+1} = iv; %#ok<AGROW>
        end
    end
end

% Union intervals per laser
U1 = merge_intervals(perLaserLists{1});
U2 = merge_intervals(perLaserLists{2});
U3 = merge_intervals(perLaserLists{3});

% -------- Objective mode: SUM (each laser's union time added together) --------
val = sum(U1(:,2) - U1(:,1)) ...
    + sum(U2(:,2) - U2(:,1)) ...
    + sum(U3(:,2) - U3(:,1));
% (sum on empty arrays is 0, so no extra guards needed)

end

%% ================== Unpack & evaluation for export ==================
function [perDrone, perGrenade] = unpack40(x, D)
perDrone = struct([]); perGrenade = struct([]);
for i=1:5
    base = 8*(i-1);
    perDrone(i).theta = x(base+1);
    perDrone(i).v     = x(base+2);
    perDrone(i).td    = [x(base+3), x(base+5), x(base+7)];
    perDrone(i).fuse  = [x(base+4), x(base+6), x(base+8)];
end
end

function [details, unions, all_blocked] = evaluate_full_plan(x, D, params, dt)
x = wrap_bounds_40D(x, D, params);

% per-drone details and intervals
details = struct('drone',[]);
for i=1:5
    base = 8*(i-1);
    theta = x(base+1);
    v     = x(base+2);
    td    = [x(base+3), x(base+5), x(base+7)];
    ff    = [x(base+4), x(base+6), x(base+8)];
    details.drone(i).theta = theta;
    details.drone(i).theta_deg = theta*180/pi;
    details.drone(i).v = v;
    for k=1:3
        t_act = td(k) + ff(k);
        z_act = max(0.0, D(i).Z0 - 0.5*params.g*(ff(k)^2));
        u = [cos(theta), sin(theta)];
        P_drop = [D(i).XY0 + v*td(k)*u, D(i).Z0];
        P_act  = [D(i).XY0 + v*t_act*u, z_act];
        details.drone(i).grenade(k).t_drop = td(k);
        details.drone(i).grenade(k).t_fuse = ff(k);
        details.drone(i).grenade(k).t_act  = t_act;
        details.drone(i).grenade(k).z_act  = z_act;
        details.drone(i).grenade(k).P_drop = P_drop;
        details.drone(i).grenade(k).P_act  = P_act;
        % durations by laser
        durL = zeros(1,3);
        for Lidx=1:3
            iv = single_smoke_intervals_for_laser(D(i), theta, v, td(k), ff(k), Lidx, params, dt);
            if ~isempty(iv), durL(Lidx) = sum(iv(:,2) - iv(:,1)); end
            details.drone(i).grenade(k).intervals{Lidx} = iv;
        end
        details.drone(i).grenade(k).dur_L = durL;
    end
end

% union per laser
perLaser = { {}, {}, {} };
for i=1:5
    for k=1:3
        for Lidx=1:3
            perLaser{Lidx}{end+1} = details.drone(i).grenade(k).intervals{Lidx}; %#ok<AGROW>
        end
    end
end
U1 = merge_intervals(perLaser{1});
U2 = merge_intervals(perLaser{2});
U3 = merge_intervals(perLaser{3});
unions = {U1, U2, U3};

% intersection across lasers
all_blocked = intersect_multi({U1, U2, U3});
end

%% ================== Constructive seeds (physics-based, for each laser) ==================
function [theta, v, t_drop, fu] = seed_single_for_laser(Di, Lidx, params)
% Constructive seed that tries to place the activation point on the segment
% from L(Lidx, t_act) to the closest point on the cylinder at time t_act.
best_total = -inf; best = [];
t_grid = linspace(6.0, 70.0, 56);
fuse_list = [0.3, 0.5, 0.8, 1.2, 1.8, 2.5, 3.5, 5.0, 7.0, 10.0, 14.0, 16.0, 18.0];
for t_act = t_grid
    L = L_pos(Lidx, t_act, params);
    S_star = closest_point_on_cylinder(L, params);
    A = L; B = S_star;
    dz = B(3) - A(3);
    for t_fuse = fuse_list
        if t_fuse > Di.T_FUSE_MAX, continue; end
        z_act = Di.Z0 - 0.5*params.g*(t_fuse^2);
        if z_act <= 0, continue; end
        if abs(dz) < 1e-9, continue; end
        s = (z_act - A(3)) / dz;
        if s < 0 || s > 1, continue; end
        Q = A + s*(B - A);           % desired smoke center at activation (x,y,z=z_act)
        Pxy = Q(1:2);
        delta = Pxy - Di.XY0;
        dist  = norm(delta);
        if t_act <= 0, continue; end
        v_req = dist / t_act;
        if v_req>=70 && v_req<=140
            theta_c = atan2(delta(2), delta(1));
            t_drop_c = t_act - t_fuse;
            % quick score for this single grenade vs intended laser
            iv = single_smoke_intervals_for_laser(Di, theta_c, v_req, t_drop_c, t_fuse, Lidx, params, 0.02);
            total = 0.0; if ~isempty(iv), total = sum(iv(:,2) - iv(:,1)); end
            if total > best_total
                best_total = total;
                best = [theta_c, v_req, t_drop_c, t_fuse];
            end
        end
    end
end
if isempty(best)
    theta = atan2(200.0 - Di.XY0(2), 0.0 - Di.XY0(1)); % aim toward artwork center as fallback
    v = 120.0; t_drop = 2.0; fu = min(1.0, Di.FUSE_UB);
else
    theta = best(1); v = best(2); t_drop = best(3); fu = best(4);
end
end

function x_seed = seed_block_all_lasers_single_drone(Di, params)
% Build a feasible 8‑tuple [theta v td1 f1 td2 f2 td3 f3] for a single drone:
% Try to cover three lasers with three grenades using physics‑based seeds,
% then enforce constant heading/speed by averaging directions & using median speed.
[th1,v1,td1,f1] = seed_single_for_laser(Di, 1, params);
[th2,v2,td2,f2] = seed_single_for_laser(Di, 2, params);
[th3,v3,td3,f3] = seed_single_for_laser(Di, 3, params);

% circular mean for heading + median speed
theta = circ_mean([th1, th2, th3]);
v     = median([v1, v2, v3]);

td = sort([td1, td2, td3]);  % rough temporal ordering
f  = [f1, f2, f3];

% enforce gaps and bounds
[td(1), td(2), td(3)] = enforce_sorted_times(td(1), td(2), td(3), params.T_DROP_MAX, params.MIN_DROP_GAP);

x_seed = [theta, v, td(1), min(f(1), Di.FUSE_UB), td(2), min(f(2), Di.FUSE_UB), td(3), min(f(3), Di.FUSE_UB)];
end

function th = circ_mean(angs)
% circular mean on [-pi,pi] → [-pi,pi]
C = mean(cos(angs));
S = mean(sin(angs));
th = atan2(S, C);
end

function [a,b,c] = enforce_sorted_times(a,b,c, TMAX, gap)
% Assumes a<=b<=c on entry (or near). Enforce 0<=a<=b<=c<=TMAX and gaps ≥ gap.
a = max(0.0, min(a, TMAX - 2*gap));
b = max(a + gap, min(b, TMAX - gap));
c = max(b + gap, min(c, TMAX));
end

%% ================== Local polishing (40D) ==================
function [x_best, f_best] = local_refine_40D(x0, D, params, dt, iters, sigma, seed)
if nargin<5 || isempty(iters), iters = 420; end
if nargin<6 || isempty(sigma)
    % [theta v td1 f1 td2 f2 td3 f3] × 5
    sigma = repmat([0.01, 0.9, 0.5, 0.2,  0.5, 0.2,  0.5, 0.2], 1, 5);
end
if nargin<7, seed = 5000; end
rng(seed);
x_best = wrap_bounds_40D(x0, D, params);
f_best = objective_40D(x_best, D, params, dt);
T = 0.30;
for it=1:iters
    cand = x_best + sigma .* randn(1,numel(x_best));
    cand = wrap_bounds_40D(cand, D, params);
    f_cand = objective_40D(cand, D, params, dt);
    if (f_cand > f_best) || (rand < exp((f_cand - f_best)/max(1e-9, T)))
        x_best = cand; f_best = f_cand;
    end
    T = T*0.996; sigma = sigma*0.997;
end
end

%% ================== Bounds & wrapping (angles, fuses, drop spacing) ==================
function x = wrap_bounds_40D(x, D, params)
% For each drone: wrap theta to [-pi,pi], clamp fuses to [0.05, UB],
% clamp v to [70,140], and enforce sorted drop times with ≥1 s gap.
for i=1:5
    base = 8*(i-1);
    % theta
    while x(base+1) < -pi, x(base+1) = x(base+1) + 2*pi; end
    while x(base+1) >  pi, x(base+1) = x(base+1) - 2*pi; end
    % speed
    x(base+2) = min(140.0, max(70.0, x(base+2)));
    % three drops/fuses
    td1 = min(params.T_DROP_MAX, max(0.0, x(base+3))); f1 = min(D(i).FUSE_UB, max(0.05, x(base+4)));
    td2 = min(params.T_DROP_MAX, max(0.0, x(base+5))); f2 = min(D(i).FUSE_UB, max(0.05, x(base+6)));
    td3 = min(params.T_DROP_MAX, max(0.0, x(base+7))); f3 = min(D(i).FUSE_UB, max(0.05, x(base+8)));
    % sort times and enforce gaps
    t = sort([td1, td2, td3]);
    [t(1), t(2), t(3)] = enforce_sorted_times(t(1), t(2), t(3), params.T_DROP_MAX, params.MIN_DROP_GAP);
    x(base+3) = t(1); x(base+5) = t(2); x(base+7) = t(3);
    % fuses already clamped
    x(base+4) = f1; x(base+6) = f2; x(base+8) = f3;
end
end

%% ================== Restart driver (JADE + polish) ==================
function [x_best, f_best] = run_one_restart_40D(seed_base, BOUNDS, D, params, POP, GENS, USE_PARFOR_INNER)
obj_fun = @(x) objective_40D(x, D, params, params.DT_EVAL);

% Physics‑informed seeds: aim each drone to block all lasers with its 3 grenades
seed = zeros(1,40);
for i=1:5
    s = seed_block_all_lasers_single_drone(D(i), params);
    seed(8*(i-1)+(1:8)) = s;
end

% Variant seeds shifting drop times (stagger to reduce overlaps)
seedA = seed;
seedB = seed;  % later drops
for i=1:5
    base = 8*(i-1);
    seedB(base+3) = min(params.T_DROP_MAX, seedB(base+3) + 2.0);
    seedB(base+5) = min(params.T_DROP_MAX, seedB(base+5) + 5.0);
    seedB(base+7) = min(params.T_DROP_MAX, seedB(base+7) + 8.0);
end
seedC = seed;  % earlier drops
for i=1:5
    base = 8*(i-1);
    seedC(base+3) = max(0, seedC(base+3) - 4.0);
    seedC(base+5) = max(0, seedC(base+5) - 1.5);
    seedC(base+7) = max(0, seedC(base+7) - 0.5);
end

% Initialize JADE
rng(10000 + seed_base);
[pop, fit, muF, muCR, archive] = jade_init(BOUNDS, POP, obj_fun);
pop(1,:) = wrap_bounds_40D(seedA, D, params); fit(1) = obj_fun(pop(1,:));
if POP >= 2, pop(2,:) = wrap_bounds_40D(seedB, D, params); fit(2) = obj_fun(pop(2,:)); end
if POP >= 3, pop(3,:) = wrap_bounds_40D(seedC, D, params); fit(3) = obj_fun(pop(3,:)); end

last_best = max(fit); stagn = 0;

for g=1:GENS
    [pop, fit, muF, muCR, archive] = jade_ask(pop, fit, muF, muCR, archive, BOUNDS, @(x)obj_fun(wrap_bounds_40D(x,D,params)), USE_PARFOR_INNER);
    [cur_best, ib] = max(fit); cur_x = pop(ib,:);
    if mod(g,40)==0
        print_best_40D(sprintf('[Restart %d] Gen %d/%d', seed_base, g, GENS), cur_x, cur_best, D, params);
    end
    if cur_best <= last_best + 1e-6
        stagn = stagn + 1;
    else
        stagn = 0;
    end
    last_best = cur_best;
    if stagn >= 80 && g > 140, break; end
end

[~, ib] = max(fit);
x_r = pop(ib,:); f_r = fit(ib);
print_best_40D(sprintf('[Restart %d] EA result', seed_base), x_r, f_r, D, params);

% Annealed local polishing
[x_ref, f_ref] = local_refine_40D(x_r, D, params, params.DT_EVAL, 480, [], 2000+seed_base);
print_best_40D(sprintf('[Restart %d] Refined-40D', seed_base), x_ref, f_ref, D, params);

x_best = x_ref; f_best = f_ref;
end

function print_best_40D(tag, x, f_approx, D, params)
fprintf('%s ALL‑blocked ≈ %.3f s\n', tag, f_approx);
for i=1:5
    base = 8*(i-1);
    th = x(base+1); v = x(base+2);
    td = [x(base+3), x(base+5), x(base+7)];
    ff = [x(base+4), x(base+6), x(base+8)];
    z  = max(0.0, D(i).Z0 - 0.5*params.g*(ff.^2));
    fprintf('  %s: th=%7.3fdeg v=%7.3f | td=[%6.2f %6.2f %6.2f] f=[%5.2f %5.2f %5.2f] z=[%6.2f %6.2f %6.2f]\n', ...
        D(i).name, th*180/pi, v, td(1), td(2), td(3), ff(1), ff(2), ff(3), z(1), z(2), z(3));
end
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
    % clamp to bounds
    for j=1:D
        ui(j) = min(BOUNDS(j,2), max(BOUNDS(j,1), ui(j)));
    end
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
while any(cand == exclude)
    cand = randi(n);
end
r = cand;
end
