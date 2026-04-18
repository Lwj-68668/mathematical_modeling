function result = solve_problem5_tasked_singlefile(D1_override)
% Partitioned solver for Problem 5:
%   - D1 fixed (if provided) to block L1; no optimization on D1.
%   - Optimize D4 & D2 to block L2 (maximize union time vs L2).
%   - Optimize D3 & D5 to block L3 (maximize union time vs L3).
% Exports detailed results to "result3_tasked.xlsx" and prints verbose logs.
%
% Usage:
%   >> parpool('threads'); % optional
%   >> result = solve_problem5_tasked_singlefile(D1_override);  % or without arg

if nargin < 1, D1_override = []; end

%% ========= Config =========
USE_PARFOR_POINTS  = true;   % 16-point face occlusion: parallel across points
USE_PARFOR_INNER   = false;  % Evaluate EA trials in parallel (enable if many cores)
USE_PARFOR_RESTART = true;   % Parallel multi-restarts

% Evolution (per 2-drone task, 16D): 强化全局性
OPT_RESTARTS = 6;
OPT_GENS     = 320;
OPT_POP      = 220;

% Physics constants
g        = 9.8;
R        = 10.0;   % smoke sphere effective radius (m)
SINK_V   = 3.0;    % smoke descent speed (m/s)
ACTIVE_S = 20.0;   % max active time after activation (s)

% Laser kinematics (L1, L2, L3)
L0 = [ 20000.0,     0.0, 2000.0;   % L1
       19000.0,   600.0, 2100.0;   % L2
       18000.0,  -600.0, 1900.0];  % L3
SPEED_L = 300.0;
U_L     = -L0 ./ vecnorm(L0,2,2);  % unit vectors to origin

% Ice sculpture cylinder
CYL_R          = 7.0;
CYL_Z_MIN      = 0.0;
CYL_Z_MAX      = 10.0;
CYL_CENTER_XY  = [0.0, 200.0];

% Drones
D = struct([]);
D(1).name = 'D1'; D(1).XY0 = [17800.0,     0.0]; D(1).Z0 = 1800.0;
D(2).name = 'D2'; D(2).XY0 = [12000.0,  1400.0]; D(2).Z0 = 1400.0;
D(3).name = 'D3'; D(3).XY0 = [ 6000.0, -3000.0]; D(3).Z0 =  700.0;
D(4).name = 'D4'; D(4).XY0 = [11000.0,  2000.0]; D(4).Z0 = 1800.0;
D(5).name = 'D5'; D(5).XY0 = [13000.0, -2000.0]; D(5).Z0 = 1300.0;

% Fuse upper bounds per drone
for i=1:5
    D(i).T_FUSE_MAX = sqrt(2*D(i).Z0/g) - 1e-6;
    D(i).FUSE_UB    = D(i).T_FUSE_MAX - 1e-4;
end

% Time steps
DT_EVAL   = 0.02;   % evolutionary evaluation
DT_EXPORT = 0.001;  % export fidelity (1 ms)

% Cylinder face samples
CYL_FACE_PTS = cylinder_face_samples(8, CYL_CENTER_XY, CYL_R, CYL_Z_MIN, CYL_Z_MAX);

% Shared params
params = struct('g',g,'R',R,'SINK_V',SINK_V,'ACTIVE_S',ACTIVE_S, ...
    'L0',L0,'SPEED_L',SPEED_L,'U_L',U_L, ...
    'CYL_R',CYL_R,'CYL_Z_MIN',CYL_Z_MIN,'CYL_Z_MAX',CYL_Z_MAX,'CYL_CENTER_XY',CYL_CENTER_XY, ...
    'DT_EVAL',DT_EVAL,'DT_EXPORT',DT_EXPORT, ...
    'CYL_FACE_PTS',CYL_FACE_PTS, 'USE_PARFOR_POINTS',USE_PARFOR_POINTS, ...
    'T_DROP_MAX',70.0, 'MIN_DROP_GAP',1.0);

% Parallel pool (optional)
if (USE_PARFOR_RESTART || USE_PARFOR_INNER || USE_PARFOR_POINTS) && isempty(gcp('nocreate'))
    try, parpool('threads'); catch, end
end

xlsfile = 'result3_tasked.xlsx';

%% ========= Part A: D1 fixed for L1 (optional) =========
if ~isempty(D1_override)
    disp('=== Task L1 (fixed D1 plan; no optimization) ===');
    d = D(1);
    theta = D1_override.theta;
    v     = D1_override.v;
    td    = D1_override.td(:).';
    fuse  = D1_override.fuse(:).';
    if numel(td)~=3 || numel(fuse)~=3
        warning('D1_override.td / fuse 必须是3元素向量；已忽略D1。');
    else
        % Ensure spacing & bounds
        [td(1),td(2),td(3)] = enforce_sorted_times( ...
            max(0,min(params.T_DROP_MAX,td(1))), ...
            max(0,min(params.T_DROP_MAX,td(2))), ...
            max(0,min(params.T_DROP_MAX,td(3))), ...
            params.T_DROP_MAX, params.MIN_DROP_GAP);
        fuse = min(d.FUSE_UB, max(0.05, fuse));

        % Evaluate per grenade vs L1
        det = struct();
        det.theta = theta; det.theta_deg = theta*180/pi; det.v = v;
        for k=1:3
            tdrop = td(k); tfuse = fuse(k);
            t_act = tdrop + tfuse;
            z_act = max(0.0, d.Z0 - 0.5*params.g*(tfuse^2));
            u = [cos(theta), sin(theta)];
            P_drop = [d.XY0 + v*tdrop*u, d.Z0];
            P_act  = [d.XY0 + v*t_act*u,  z_act];
            iv = single_smoke_intervals_for_laser(d, theta, v, tdrop, tfuse, 1, params, DT_EXPORT);
            dur = 0; if ~isempty(iv), dur = sum(iv(:,2)-iv(:,1)); end
            det.grenade(k).tdrop = tdrop; det.grenade(k).tfuse = tfuse; det.grenade(k).tact = t_act;
            det.grenade(k).P_drop = P_drop; det.grenade(k).P_act = P_act;
            det.grenade(k).dur_L1 = dur; det.grenade(k).intervals{1} = iv;
        end
        % Union vs L1
        U1 = merge_intervals({det.grenade(1).intervals{1}, det.grenade(2).intervals{1}, det.grenade(3).intervals{1}});
        s1 = sum(U1(:,2)-U1(:,1));
        fprintf('D1 fixed → L1 union = %.3f s\n', s1);

        % Export: D1 sheet & L1 union
        headers = {'UAV ID','Heading(deg)','Speed(m/s)','Grenade#','Drop t','Fuse t','Act t', ...
                   'Drop x','Drop y','Drop z','Act x','Act y','Act z','Dur vs L1 (s)'};
        rows = {};
        for k=1:3
            rows(end+1,:) = {d.name, mod(det.theta_deg,360), det.v, k, ...
                det.grenade(k).tdrop, det.grenade(k).tfuse, det.grenade(k).tact, ...
                det.grenade(k).P_drop(1), det.grenade(k).P_drop(2), det.grenade(k).P_drop(3), ...
                det.grenade(k).P_act(1),  det.grenade(k).P_act(2),  det.grenade(k).P_act(3), ...
                det.grenade(k).dur_L1};
        end
        writecell([headers; rows], xlsfile, 'Sheet','L1_D1_fixed','WriteMode','overwritesheet');
        write_interval_sheet(U1, 'L1_union', xlsfile);

        result.L1_D1_fixed.details = det;
        result.L1_D1_fixed.union   = U1;
        result.L1_D1_fixed.total_s = s1;
    end
else
    disp('=== Task L1 (no D1 override provided; skipping) ===');
end

%% ========= Part B: L2 with D4 + D2 =========
disp('=== Task L2 (optimize D4 + D2) ===');
[dets_L2, union_L2, bestF_L2, xbest_L2] = optimize_two_drones_for_one_laser( ...
    [4,2], 2, D, params, OPT_POP, OPT_GENS, OPT_RESTARTS, USE_PARFOR_INNER);

fprintf('[Task L2] union(L2) = %.3f s\n', bestF_L2);
% Export L2 sheets
export_task_to_excel('L2_D4&D2', 2, [D(4), D(2)], dets_L2, union_L2, xlsfile);

% ====== A 方案：只抛光时序（默认仅抛光 dur=0 的弹）======
ONLY_ZERO = true;  % 改为 false 可对所有弹抛光
[dets_L2_pol, union_L2_pol, gains_L2] = polish_task(dets_L2, [D(4), D(2)], 2, params, ONLY_ZERO);
fprintf('[Polish L2] union %.3f s  →  %.3f s  (Δ=%.3f)\n', ...
        sum(union_L2(:,2)-union_L2(:,1)), sum(union_L2_pol(:,2)-union_L2_pol(:,1)), ...
        sum(union_L2_pol(:,2)-union_L2_pol(:,1)) - sum(union_L2(:,2)-union_L2(:,1)));
% 导出抛光后的结果（新表）
export_task_to_excel('L2_D4&D2 (polished)', 2, [D(4), D(2)], dets_L2_pol, union_L2_pol, xlsfile);
% 可选：更新主 result 为抛光后
dets_L2 = dets_L2_pol; union_L2 = union_L2_pol; bestF_L2 = sum(union_L2(:,2)-union_L2(:,1));

result.L2.drones  = [4,2];
result.L2.details = dets_L2;
result.L2.union   = union_L2;
result.L2.total_s = bestF_L2;
result.L2.xbest   = xbest_L2;

%% ========= Part C: L3 with D3 + D5 =========
disp('=== Task L3 (optimize D3 + D5) ===');
[dets_L3, union_L3, bestF_L3, xbest_L3] = optimize_two_drones_for_one_laser( ...
    [3,5], 3, D, params, OPT_POP, OPT_GENS, OPT_RESTARTS, USE_PARFOR_INNER);

fprintf('[Task L3] union(L3) = %.3f s\n', bestF_L3);
% Export L3 sheets
export_task_to_excel('L3_D3&D5', 3, [D(3), D(5)], dets_L3, union_L3, xlsfile);

% ====== A 方案：只抛光时序（默认仅抛光 dur=0 的弹）======
ONLY_ZERO = true;
[dets_L3_pol, union_L3_pol, gains_L3] = polish_task(dets_L3, [D(3), D(5)], 3, params, ONLY_ZERO);
fprintf('[Polish L3] union %.3f s  →  %.3f s  (Δ=%.3f)\n', ...
        sum(union_L3(:,2)-union_L3(:,1)), sum(union_L3_pol(:,2)-union_L3_pol(:,1)), ...
        sum(union_L3_pol(:,2)-union_L3_pol(:,1)) - sum(union_L3(:,2)-union_L3(:,1)));
export_task_to_excel('L3_D3&D5 (polished)', 3, [D(3), D(5)], dets_L3_pol, union_L3_pol, xlsfile);
dets_L3 = dets_L3_pol; union_L3 = union_L3_pol; bestF_L3 = sum(union_L3(:,2)-union_L3(:,1));

result.L3.drones  = [3,5];
result.L3.details = dets_L3;
result.L3.union   = union_L3;
result.L3.total_s = bestF_L3;
result.L3.xbest   = xbest_L3;

disp('=== All tasks done. Excel written to result3_tasked.xlsx ===');

end

%% ================== Task optimizer: 2 drones vs 1 laser ==================
function [details, U, bestF, x_best] = optimize_two_drones_for_one_laser(idxPair, laser_idx, D, params, POP, GENS, RESTARTS, USE_PARFOR_INNER)
% Decision: [theta1 v1 td11 f11 td12 f12 td13 f13  theta2 v2 td21 f21 td22 f22 td23 f23] → 16D
% Objective: maximize union time vs given laser_idx (SUM over this single laser)

% Build bounds
B = zeros(16,2);
for p=1:2
    di = D(idxPair(p));
    base = 8*(p-1);
    B(base+1,:) = [-pi, +pi];    % theta
    B(base+2,:) = [70, 140];     % speed
    for k=0:2
        B(base+3+2*k,:) = [0.0, params.T_DROP_MAX];     % td
        B(base+4+2*k,:) = [0.05, di.FUSE_UB];           % fuse
    end
end

% objective
obj_fun = @(x) objective_16D_one_laser(wrap_bounds_16D(x, D, idxPair, params), D, idxPair, laser_idx, params, params.DT_EVAL);

% Multi-restart JADE (+ polish)
resultsX = cell(RESTARTS,1); resultsF = zeros(RESTARTS,1);
if ~USE_PARFOR_INNER && ~isempty(gcp('nocreate'))
    % 欢迎直接开 USE_PARFOR_INNER=true；此处保守串行求值多重重启
end

parfor r=1:RESTARTS
    [xr, fr] = run_one_restart_16D(r, B, D, idxPair, laser_idx, params, POP, GENS, obj_fun, USE_PARFOR_INNER);
    resultsX{r} = xr; resultsF(r) = fr;
end
[bestF, ib] = max(resultsF);
x_best = resultsX{ib};
fprintf('  [Best-16D] union(L%d) ≈ %.3f s\n', laser_idx, bestF);

% 细评与细节
[details, U] = evaluate_16D_plan(x_best, D, idxPair, laser_idx, params, params.DT_EXPORT);

% 控制台打印
for p=1:2
    di = D(idxPair(p));
    base = 8*(p-1);
    th = x_best(base+1); v = x_best(base+2);
    td = [x_best(base+3), x_best(base+5), x_best(base+7)];
    ff = [x_best(base+4), x_best(base+6), x_best(base+8)];
    z  = max(0.0, di.Z0 - 0.5*params.g*(ff.^2));
    fprintf('  %s→L%d: th=%7.3fdeg v=%7.3f | td=[%6.2f %6.2f %6.2f] f=[%5.2f %5.2f %5.2f] z=[%6.2f %6.2f %6.2f]\n', ...
        di.name, laser_idx, th*180/pi, v, td(1), td(2), td(3), ff(1), ff(2), ff(3), z(1), z(2), z(3));
end
end

function [x_best, f_best] = run_one_restart_16D(seed_base, B, D, idxPair, laser_idx, params, POP, GENS, obj_fun, USE_PARFOR_INNER)
% Seeds per drone aimed at the target laser
seed = zeros(1,16);
for p=1:2
    di = D(idxPair(p));
    sp = seed_single_for_laser(di, laser_idx, params);  % [theta v td1 f1 td2 f2 td3 f3]
    seed(8*(p-1)+(1:8)) = sp;
end
% Time-staggered variants
seedA = seed;
seedB = seed; for p=1:2, b=8*(p-1); seedB(b+3:b+7) = min(params.T_DROP_MAX, seedB(b+3:b+7) + [2 0 5 0 8] ); end
seedC = seed; for p=1:2, b=8*(p-1); seedC(b+3:b+7) = max(0, seedC(b+3:b+7) - [4 0 1.5 0 0.5] ); end

% JADE init
rng(30000 + seed_base);
[pop, fit, muF, muCR, archive] = jade_init(B, POP, obj_fun);
pop(1,:) = wrap_bounds_16D(seedA, D, idxPair, params); fit(1) = obj_fun(pop(1,:));
if POP>=2, pop(2,:) = wrap_bounds_16D(seedB, D, idxPair, params); fit(2)=obj_fun(pop(2,:)); end
if POP>=3, pop(3,:) = wrap_bounds_16D(seedC, D, idxPair, params); fit(3)=obj_fun(pop(3,:)); end

last_best = max(fit); stagn=0;
for g=1:GENS
    [pop, fit, muF, muCR, archive] = jade_ask(pop, fit, muF, muCR, archive, B, @(x)obj_fun(wrap_bounds_16D(x,D,idxPair,params)), USE_PARFOR_INNER);
    [cur_best,ib] = max(fit);
    if mod(g,40)==0
        fprintf('    [R%d] Gen %3d/%3d, best ≈ %.3f s\n', seed_base, g, GENS, cur_best);
    end
    if cur_best <= last_best + 1e-6, stagn=stagn+1; else, stagn=0; end
    last_best = cur_best;
    if stagn>=80 && g>140, break; end
end
[~,ib] = max(fit); x_r = pop(ib,:); f_r = fit(ib);

% Local polish
[x_best, f_best] = local_refine_16D(x_r, D, idxPair, params, params.DT_EVAL, 420, [], 7000+seed_base, obj_fun);
end

function [details, U] = evaluate_16D_plan(x, D, idxPair, laser_idx, params, dt)
x = wrap_bounds_16D(x, D, idxPair, params);
details = struct('drone',[]);

perList = {};
for p=1:2
    di = D(idxPair(p));
    base = 8*(p-1);
    th = x(base+1); v = x(base+2);
    td = [x(base+3), x(base+5), x(base+7)];
    ff = [x(base+4), x(base+6), x(base+8)];
    details.drone(p).name = di.name;
    details.drone(p).theta = th; details.drone(p).theta_deg = th*180/pi; details.drone(p).v=v;
    for k=1:3
        tdrop = td(k); tfuse = ff(k);
        t_act = tdrop + tfuse;
        z_act = max(0.0, di.Z0 - 0.5*params.g*(tfuse^2));
        u = [cos(th), sin(th)];
        P_drop = [di.XY0 + v*tdrop*u, di.Z0];
        P_act  = [di.XY0 + v*t_act*u,  z_act];
        iv = single_smoke_intervals_for_laser(di, th, v, tdrop, tfuse, laser_idx, params, dt);
        dur = 0; if ~isempty(iv), dur = sum(iv(:,2)-iv(:,1)); end
        details.drone(p).grenade(k).tdrop = tdrop;
        details.drone(p).grenade(k).tfuse = tfuse;
        details.drone(p).grenade(k).tact  = t_act;
        details.drone(p).grenade(k).z_act = z_act;
        details.drone(p).grenade(k).P_drop= P_drop;
        details.drone(p).grenade(k).P_act = P_act;
        details.drone(p).grenade(k).dur   = dur;
        details.drone(p).grenade(k).intervals = iv;
        perList{end+1} = iv; %#ok<AGROW>
    end
end
U = merge_intervals(perList);
end

function export_task_to_excel(sheetprefix, laser_idx, dpair, details, U, xlsfile)
% Table (each grenade a row)
headers = {'UAV ID','Heading(deg)','Speed(m/s)','Grenade#','Drop t','Fuse t','Act t', ...
           'Drop x','Drop y','Drop z','Act x','Act y','Act z', sprintf('Dur vs L%d (s)',laser_idx)};
rows = {};
for p=1:2
    for k=1:3
        G = details.drone(p).grenade(k);
        rows(end+1,:) = {dpair(p).name, mod(details.drone(p).theta_deg,360), details.drone(p).v, k, ...
            G.tdrop, G.tfuse, G.tact, ...
            G.P_drop(1), G.P_drop(2), G.P_drop(3), ...
            G.P_act(1),  G.P_act(2),  G.P_act(3), ...
            G.dur};
    end
end
writecell([headers; rows], xlsfile, 'Sheet',[sheetprefix,' Table'], 'WriteMode','overwritesheet');
% Plan sheet
plan_headers = {'UAV ID','theta_rad','theta_deg','theta_deg_360','v', ...
                't_d1','t_f1','t_act1','z_act1', ...
                't_d2','t_f2','t_act2','z_act2', ...
                't_d3','t_f3','t_act3','z_act3'};
plan_rows = {};
for p=1:2
    th = details.drone(p).theta;
    th_deg = details.drone(p).theta_deg;
    th_360 = mod(th_deg,360);
    v = details.drone(p).v;
    for k=1:3
        G = details.drone(p).grenade(k);
        plan_rows{p,1} = dpair(p).name;                %#ok<*AGROW>
        plan_rows{p,2} = th;
        plan_rows{p,3} = th_deg;
        plan_rows{p,4} = th_360;
        plan_rows{p,5} = v;
        plan_rows{p,5+4*(k-1)+1} = G.tdrop;
        plan_rows{p,5+4*(k-1)+2} = G.tfuse;
        plan_rows{p,5+4*(k-1)+3} = G.tact;
        plan_rows{p,5+4*(k-1)+4} = G.z_act;
    end
end
writecell([plan_headers; plan_rows], xlsfile, 'Sheet',[sheetprefix,' Plan'], 'WriteMode','overwritesheet');
% Union sheet
write_interval_sheet(U, [sheetprefix,' Union'], xlsfile);
end

%% ================== Objective 16D (single laser, union) ==================
function val = objective_16D_one_laser(x, D, idxPair, laser_idx, params, dt)
perList = {};
for p=1:2
    di = D(idxPair(p));
    base = 8*(p-1);
    th = x(base+1); v = x(base+2);
    td = [x(base+3), x(base+5), x(base+7)];
    ff = [x(base+4), x(base+6), x(base+8)];
    for k=1:3
        iv = single_smoke_intervals_for_laser(di, th, v, td(k), ff(k), laser_idx, params, dt);
        perList{end+1} = iv; %#ok<AGROW>
    end
end
U = merge_intervals(perList);
val = sum(U(:,2) - U(:,1));
end

%% ================== Wrap (angles/speeds/times/gaps) for 16D ==================
function x = wrap_bounds_16D(x, D, idxPair, params)
for p=1:2
    base = 8*(p-1);
    di = D(idxPair(p));
    % theta
    while x(base+1) < -pi, x(base+1) = x(base+1) + 2*pi; end
    while x(base+1) >  pi, x(base+1) = x(base+1) - 2*pi; end
    % speed
    x(base+2) = min(140.0, max(70.0, x(base+2)));
    % drops/fuses
    td1 = min(params.T_DROP_MAX, max(0.0, x(base+3))); f1 = min(di.FUSE_UB, max(0.05, x(base+4)));
    td2 = min(params.T_DROP_MAX, max(0.0, x(base+5))); f2 = min(di.FUSE_UB, max(0.05, x(base+6)));
    td3 = min(params.T_DROP_MAX, max(0.0, x(base+7))); f3 = min(di.FUSE_UB, max(0.05, x(base+8)));
    t = sort([td1, td2, td3]);
    [t(1),t(2),t(3)] = enforce_sorted_times(t(1),t(2),t(3), params.T_DROP_MAX, params.MIN_DROP_GAP);
    x(base+3) = t(1); x(base+5) = t(2); x(base+7) = t(3);
    x(base+4) = f1;   x(base+6) = f2;   x(base+8) = f3;
end
end

function [x_best, f_best] = local_refine_16D(x0, D, idxPair, params, dt, iters, sigma, seed, obj_fun)
if nargin<6 || isempty(iters), iters = 360; end
if nargin<7 || isempty(sigma), sigma = repmat([0.01,0.9,0.5,0.2, 0.5,0.2, 0.5,0.2],1,2); end
if nargin<8, seed = 9001; end
rng(seed);
x_best = wrap_bounds_16D(x0, D, idxPair, params);
f_best = obj_fun(x_best);
T = 0.28;
for it=1:iters
    cand = x_best + sigma .* randn(1,16);
    cand = wrap_bounds_16D(cand, D, idxPair, params);
    f_cand = obj_fun(cand);
    if (f_cand > f_best) || (rand < exp((f_cand - f_best)/max(1e-9, T)))
        x_best = cand; f_best = f_cand;
    end
    T = T*0.996; sigma = sigma*0.997;
end
end

%% ================== Occlusion & geometry (same as前文) ==================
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
x = P(1); y = P(2); z = P(3);
wx = x - params.CYL_CENTER_XY(1); wy = y - params.CYL_CENTER_XY(2);
rxy = hypot(wx, wy);
if rxy < 1e-12
    lat_x = params.CYL_CENTER_XY(1) + params.CYL_R; lat_y = params.CYL_CENTER_XY(2);
else
    lat_x = params.CYL_CENTER_XY(1) + (wx/rxy)*params.CYL_R;
    lat_y = params.CYL_CENTER_XY(2) + (wy/rxy)*params.CYL_R;
end
lat_z = min(params.CYL_Z_MAX, max(params.CYL_Z_MIN, z)); P_lat = [lat_x, lat_y, lat_z];
if rxy <= params.CYL_R, top_x = x; top_y = y;
else, top_x = params.CYL_CENTER_XY(1) + (wx/rxy)*params.CYL_R; top_y = params.CYL_CENTER_XY(2) + (wy/rxy)*params.CYL_R;
end
P_top = [top_x, top_y, params.CYL_Z_MAX]; P_bot = [top_x, top_y, params.CYL_Z_MIN];
d_lat = norm(P - P_lat); d_top = norm(P - P_top); d_bot = norm(P - P_bot);
if d_lat <= d_top && d_lat <= d_bot, Sstar = P_lat; elseif d_top <= d_bot, Sstar = P_top; else, Sstar = P_bot; end
end

function vals = occlusion_margin_vec(ts, P_act_xy, z_act, t_act, laser_idx, params)
T = numel(ts);
L = L_pos(laser_idx, ts, params);
P = [P_act_xy(1)*ones(T,1), P_act_xy(2)*ones(T,1), z_act - params.SINK_V*(ts(:)-t_act)];
K = size(params.CYL_FACE_PTS,1);
dmax = -inf(T,1);
if params.USE_PARFOR_POINTS
    Dd = -inf(T,K);
    parfor k = 1:K
        S = params.CYL_FACE_PTS(k,:);
        AB = bsxfun(@minus, S, L); AP = P - L;
        ab2 = sum(AB.^2,2); dotp = sum(AP.*AB,2);
        tau = max(0, min(1, dotp ./ max(ab2, eps)));
        closest = L + AB.*tau;
        d = sqrt(sum((P - closest).^2,2));
        Dd(:,k) = d;
    end
    dmax = max(Dd,[],2);
else
    for k=1:K
        S = params.CYL_FACE_PTS(k,:);
        AB = bsxfun(@minus, S, L); AP = P - L;
        ab2 = sum(AB.^2,2); dotp = sum(AP.*AB,2);
        tau = max(0, min(1, dotp ./ max(ab2, eps)));
        closest = L + AB.*tau;
        d = sqrt(sum((P - closest).^2,2));
        dmax = max(dmax, d);
    end
end
vals = dmax - params.R;
end

function intervals = single_smoke_intervals_for_laser(Di, theta, v, t_drop, t_fuse, laser_idx, params, dt)
if ~(v>=70 && v<=140) || t_drop<0 || ~(t_fuse>=0 && t_fuse<=Di.T_FUSE_MAX)
    intervals = zeros(0,2); return;
end
t_act = t_drop + t_fuse;
z_act = Di.Z0 - 0.5*params.g*(t_fuse^2);
if z_act <= 1e-9, intervals = zeros(0,2); return; end
u = [cos(theta), sin(theta)];
P_act_xy = Di.XY0 + v*t_act*u;
t_end = t_act + min(params.ACTIVE_S, z_act/params.SINK_V);
if t_end <= t_act, intervals = zeros(0,2); return; end
ts = (t_act:dt:t_end).';
vals = occlusion_margin_vec(ts, P_act_xy, z_act, t_act, laser_idx, params);
intervals = zeros(0,2); inside = (vals(1)<=0); if inside, start_t = ts(1); else, start_t = []; end
for i=1:numel(ts)-1
    f0=vals(i); f1=vals(i+1); t0=ts(i); t1=ts(i+1);
    if f0<=0 && f1<=0
        if ~inside, start_t=t0; inside=true; end
    elseif f0>0 && f1>0
        if inside, intervals(end+1,:)=[start_t,t1]; inside=false; end %#ok<AGROW>
    else
        tc = refine_zero(t0,t1,f0,f1,P_act_xy,z_act,t_act,laser_idx,params);
        if f0>0 && f1<=0, if ~inside, start_t=tc; inside=true; end
        else, if inside, intervals(end+1,:)=[start_t,tc]; inside=false; end
        end
    end
end
if inside && ~isempty(start_t), intervals(end+1,:)=[start_t,ts(end)]; end %#ok<AGROW>
if ~isempty(intervals)
    dur = intervals(:,2)-intervals(:,1);
    intervals = intervals(dur>=1e-3,:);
end
end

function tc = refine_zero(t0,t1,f0,f1,P_act_xy,z_act,t_act,laser_idx,params)
a=t0; b=t1; fa=f0; fb=f1;
for k=1:25
    m=0.5*(a+b);
    fm = occlusion_margin_vec(m, P_act_xy, z_act, t_act, laser_idx, params);
    if fa*fm<=0, b=m; fb=fm; else, a=m; fa=fm; end
    if (b-a)<=1e-3, break; end
end
tc=0.5*(a+b);
end

function iv = merge_intervals(list_of_ivs)
arr = [];
for i=1:numel(list_of_ivs), A=list_of_ivs{i}; if ~isempty(A), arr=[arr;A]; end %#ok<AGROW>
end
if isempty(arr), iv=zeros(0,2); return; end
arr = sortrows(arr,1);
iv = arr(1,:);
for i=2:size(arr,1)
    s=arr(i,1); e=arr(i,2);
    if s <= iv(end,2) + 1e-9, iv(end,2)=max(iv(end,2),e); else, iv(end+1,:)=[s,e]; end %#ok<AGROW>
end
end

function [a,b,c] = enforce_sorted_times(a,b,c, TMAX, gap)
a = max(0.0, min(a, TMAX - 2*gap));
b = max(a + gap, min(b, TMAX - gap));
c = max(b + gap, min(c, TMAX));
end

function write_interval_sheet(ivs, sheetname, xlsfile)
if isempty(ivs)
    T = table([],[],[], 'VariableNames',{'start_s','end_s','duration_s'});
else
    T = table(ivs(:,1),ivs(:,2),ivs(:,2)-ivs(:,1), 'VariableNames',{'start_s','end_s','duration_s'});
end
writetable(T, xlsfile, 'Sheet',sheetname, 'WriteMode','overwritesheet');
end

%% ================== Constructive seed for a specific laser ==================
function x = seed_single_for_laser(Di, Lidx, params)
% Returns [theta v td1 f1 td2 f2 td3 f3] for one drone vs specific laser
best_total = -inf; best = [];
t_grid = linspace(6.0, 70.0, 56);
fuse_list = [0.3, 0.5, 0.8, 1.2, 1.8, 2.5, 3.5, 5.0, 7.0, 10.0, 14.0, 16.0, 18.0];
for t_act = t_grid
    L = L_pos(Lidx, t_act, params);
    S_star = closest_point_on_cylinder(L, params);
    A=L; B=S_star; dz=B(3)-A(3);
    for t_fuse = fuse_list
        if t_fuse > Di.T_FUSE_MAX, continue; end
        z_act = Di.Z0 - 0.5*params.g*(t_fuse^2);
        if z_act<=0 || abs(dz)<1e-9, continue; end
        s = (z_act - A(3)) / dz; if s<0 || s>1, continue; end
        Q = A + s*(B-A); Pxy = Q(1:2);
        delta = Pxy - Di.XY0; dist = norm(delta);
        if t_act<=0, continue; end
        v_req = dist / t_act;
        if v_req>=70 && v_req<=140
            theta_c = atan2(delta(2), delta(1));
            t_drop_c = t_act - t_fuse;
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
    theta = atan2(200.0 - Di.XY0(2), 0.0 - Di.XY0(1));
    v = 120.0; td = [2.0, 4.0, 6.0]; fu = min(1.0, Di.FUSE_UB)*[1,1,1];
else
    theta = best(1); v = best(2); td = [best(3), best(3)+2.0, best(3)+4.0];
    fu = min(best(4), Di.FUSE_UB)*[1,1,1];
end
% enforce spacing
[td(1),td(2),td(3)] = enforce_sorted_times(td(1),td(2),td(3), params.T_DROP_MAX, params.MIN_DROP_GAP);
x = [theta, v, td(1), min(fu(1),Di.FUSE_UB), td(2), min(fu(2),Di.FUSE_UB), td(3), min(fu(3),Di.FUSE_UB)];
end

%% ================== JADE (init/ask) ==================
function [pop, fit, muF, muCR, archive] = jade_init(BOUNDS, NP, obj_fun)
D = size(BOUNDS,1);
H = zeros(NP, D);
for j=1:D
    lo=BOUNDS(j,1); hi=BOUNDS(j,2);
    cut=linspace(0,1,NP+1); u=rand(1,NP);
    pts = cut(1:NP) + u .* (cut(2:end) - cut(1:NP));
    H(:,j) = lo + pts(randperm(NP))*(hi-lo);
end
pop = H; fit=zeros(NP,1);
for i=1:NP, fit(i)=obj_fun(pop(i,:)); end
muF = 0.7; muCR = 0.6; archive = zeros(0,D);
end

function [pop, fit, muF, muCR, archive] = jade_ask(pop, fit, muF, muCR, archive, BOUNDS, obj_fun, USE_PARFOR_INNER)
[N,D] = size(pop);
p = 0.2; c = 0.1;
[~, idx_sorted] = sort(fit,'descend'); pbest_cut = max(2, ceil(p*N));
trials = zeros(N,D); meta=zeros(N,4); A=archive;

for i=1:N
    xi=pop(i,:); Fi=sample_cauchy(muF,0.1); Fi=min(Fi,1.0);
    CRi=min(1.0,max(0.0,muCR+0.1*randn()));
    p_idx=idx_sorted(randi(pbest_cut)); xp=pop(p_idx,:);
    r1=randi_except(N,[i,p_idx]); xr1=pop(r1,:);
    if (~isempty(A)) && (rand<0.5), xr2=A(randi(size(A,1)),:);
    else, r2=randi_except(N,[i,p_idx,r1]); xr2=pop(r2,:); end
    vi = xi + Fi*(xp - xi) + Fi*(xr1 - xr2);
    ui = xi; jrand=randi(D);
    for j=1:D, if (rand<CRi)||(j==jrand), ui(j)=vi(j); end, end
    % clamp to bounds
    for j=1:D, ui(j)=min(BOUNDS(j,2),max(BOUNDS(j,1),ui(j))); end
    trials(i,:)=ui; meta(i,:)=[i,Fi,CRi,jrand];
end

fvals = zeros(N,1);
if USE_PARFOR_INNER && ~isempty(gcp('nocreate'))
    parfor i=1:N, fvals(i)=obj_fun(trials(i,:)); end
else
    for i=1:N, fvals(i)=obj_fun(trials(i,:)); end
end

F_list=[]; CR_list=[];
new_pop=pop; new_fit=fit;
for k=1:N
    i=meta(k,1); ui=trials(k,:); fu=fvals(k);
    if fu >= fit(i)
        new_pop(i,:)=ui; new_fit(i)=fu;
        archive(end+1,:)=pop(i,:); %#ok<AGROW>
        F_list(end+1)=meta(k,2); CR_list(end+1)=meta(k,3); %#ok<AGROW>
    end
end
pop=new_pop; fit=new_fit;
if size(archive,1)>N, archive=archive(randperm(size(archive,1),N),:); end
if ~isempty(F_list)
    F_arr=F_list(:); muF_new = sum(F_arr.^2)/max(sum(F_arr),eps);
    muF=(1-c)*muF + c*muF_new; muCR=(1-c)*muCR + c*mean(CR_list);
end
end

function Fi = sample_cauchy(mu, scale)
Fi=-1; while Fi<=0, Fi = mu + scale * tan(pi*(rand - 0.5)); end
end
function r = randi_except(n, exclude)
cand=randi(n); while any(cand==exclude), cand=randi(n); end; r=cand;
end

%% ================== [NEWLY ADDED] A 方案: 时序抛光补丁 ==================
function [details2, U2, gains] = polish_task(details, dpair, laser_idx, params, only_zero)
% Local time polishing for one task (2 drones vs 1 laser).
% - details: evaluate_16D_plan(...) 返回的结构体
% - dpair:   [D(i1), D(i2)]，两架机的静态参数
% - only_zero: true ⇒ 只抛光当前 dur=0 的弹；false ⇒ 全部抛光
details2 = details; gains = [];
gap = 1.0;                 % 最小投放间隔（秒）
TMAX = params.T_DROP_MAX;  % 最大可投放时刻

for p = 1:2
    di = dpair(p);
    th = details2.drone(p).theta;
    v  = details2.drone(p).v;

    % 取原始三发的 td、f 并算出可行窗口，保证与邻弹的 1s 间隔
    td = zeros(1,3); ff = zeros(1,3); dur0 = zeros(1,3);
    for k=1:3
        td(k)  = details2.drone(p).grenade(k).tdrop;
        ff(k)  = details2.drone(p).grenade(k).tfuse;
        dur0(k)= details2.drone(p).grenade(k).dur;
    end

    for k = 1:3
        % 仅对 0 秒（或 only_zero=false）做抛光
        if only_zero && dur0(k) > 0, continue; end

        % 相邻弹决定的 td 窗口
        if k==1, td_lo = 0;          else, td_lo = td(k-1) + gap; end
        if k==3, td_hi = TMAX;       else, td_hi = td(k+1) - gap; end
        td_lo = max(0, td_lo); td_hi = min(TMAX, td_hi);
        if td_lo > td_hi, continue; end

        % 以当前值为中心的小范围抛光（两轮，步长递减）
        [td_best, f_best, best_dur, best_iv] = local_polish_one( ...
            di, th, v, td(k), ff(k), laser_idx, params, td_lo, td_hi);

        % 写回
        details2.drone(p).grenade(k).tdrop = td_best;
        details2.drone(p).grenade(k).tfuse = f_best;
        details2.drone(p).grenade(k).tact  = td_best + f_best;
        details2.drone(p).grenade(k).z_act = max(0.0, di.Z0 - 0.5*params.g*(f_best^2));
        details2.drone(p).grenade(k).intervals = best_iv;
        details2.drone(p).grenade(k).dur   = best_dur;

        % 位置也更新（便于导出）
        u = [cos(th), sin(th)];
        P_drop = [di.XY0 + v*td_best*u, di.Z0];
        P_act  = [di.XY0 + v*(td_best+f_best)*u, details2.drone(p).grenade(k).z_act];
        details2.drone(p).grenade(k).P_drop = P_drop;
        details2.drone(p).grenade(k).P_act  = P_act;

        gains(end+1,:) = [p, k, dur0(k), best_dur]; %#ok<AGROW>
    end
end

% 重新汇总并集
perList = {};
for p=1:2
    for k=1:3
        perList{end+1} = details2.drone(p).grenade(k).intervals; %#ok<AGROW>
    end
end
U2 = merge_intervals(perList);
end


function [td_best, f_best, best_dur, best_iv] = local_polish_one( ...
    di, th, v, td0, f0, laser_idx, params, td_lo, td_hi)
% 在 [td_lo, td_hi] × [0.05, FUSE_UB] 内做两轮网格+爬山以最大化时长
td_best = td0; f_best = f0;
[best_dur, best_iv] = eval_one(di, th, v, td_best, f_best, laser_idx, params);

ranges = [0.9, 0.25];              % 两轮半径（秒）
steps  = [0.10, 0.03];             % 对应步长
for pass = 1:2
    R = ranges(pass); h = steps(pass);
    cand_td = clip(td_best + (-R:h:R), td_lo, td_hi);
    cand_f  = clip(f_best + (-R:h:R), 0.05, di.FUSE_UB);
    for i=1:numel(cand_td)
        for j=1:numel(cand_f)
            td1 = cand_td(i); f1 = cand_f(j);
            [dur, iv] = eval_one(di, th, v, td1, f1, laser_idx, params);
            if dur > best_dur + 1e-6 || (abs(dur-best_dur)<=1e-6 && abs(td1-td_best)+abs(f1-f_best) < 1e-6)
                best_dur = dur; best_iv = iv; td_best = td1; f_best = f1;
            end
        end
    end
end
end


function [dur, iv] = eval_one(di, th, v, tdrop, tfuse, laser_idx, params)
iv = single_smoke_intervals_for_laser(di, th, v, tdrop, tfuse, laser_idx, params, params.DT_EXPORT);
if isempty(iv), dur = 0.0; else, dur = sum(iv(:,2)-iv(:,1)); end
end

function y = clip(x, lo, hi)
y = x; y(y<lo)=lo; y(y>hi)=hi;
end