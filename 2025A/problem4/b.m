function result = solve_problem4_singlefile()
% solve_problem4_singlefile  (Improved)
% Problem 4: D1, D2, D3 → L1; one grenade per drone (total 3)
% Upgrades:
%  - Re-parameterization: per drone [t_act, z_act, act_x, act_y]
%  - Soft surrogate during global search (logistic cover + soft AND/OR)
%  - Annealed smoothing + multi-fidelity (rays 4->8 per face, dt 0.02->0.01)
%  - L-SHADE with linear population reduction, archive, pbest
%  - Cooperative coevolution (per-drone 4D polish cycles)
%  - Final hard evaluation (16-point robust occlusion) at 1 ms
%  - Excel export "result2.xlsx" keeping your original sheet structure
%
% Usage:
%   >> parpool('threads');   % optional
%   >> result = solve_problem4_singlefile();

%% ========= Global / Solver configuration =========
USE_PARFOR_POINTS  = true;   % 16-point occlusion: parallel over points when used
USE_PARFOR_INNER   = false;  % Parallel EA individual evaluations (set true if many cores)
NUM_ISLANDS        = 3;      % independent L-SHADE runs (diversity)
CC_CYCLES          = 2;      % cooperative coevolution cycles (per-drone 4D refinement)
SEED               = 2025;   % base RNG seed

% L-SHADE params (per island)
GENS_MAIN   = 220;                 % generations main 12D
POP_INIT    = 20*12;               % initial pop ~ 20*D
POP_FINAL   = 6*12;                % reduced to ~6*D
P_PBESTS    = [0.10, 0.20, 0.30];  % different pbest fractions across islands

% Local "hard" polish (annealed random search)
LOCAL_ITERS = 300;

% Multi-fidelity + smoothing schedule for MAIN search
SIGMA_START = 3.0;     % m (soft radius smoothing)
SIGMA_END   = 0.6;
DT_FAST     = 0.02;    % s
DT_MED      = 0.01;    % s (late in main phase)
RAYS_FACE_EARLY = 4;   % per face (total rays = 2*RAYS_FACE)
RAYS_FACE_LATE  = 8;

% Overlap penalty (encourage staggered blocking early; fade to 0)
LAMBDA_START = 0.07;
LAMBDA_END   = 0.00;

% Bounds for re-parameterization: [t_act, z_act, act_x, act_y] per drone
% Constant bounds, feasibility enforced by repair inside evaluation.
TACT_LO  = 0.5;    TACT_HI  = 65.0;   % s (act soon enough to matter)
ZACT_LO  = 5.0;                     % m (avoid z≈0 where active time collapses)
% XY activation bounds (wide but reasonable around scene)
X_LO = -5000.0;  X_HI = 20000.0;
Y_LO = -10000.0; Y_HI =  10000.0;

%% ========= Physics constants =========
g        = 9.8;
R        = 10.0;   % smoke effective radius (m)
SINK_V   = 3.0;    % smoke descent speed (m/s)
ACTIVE_S = 20.0;   % max active time (s)
DT_EXPORT = 0.001; % final evaluation timestep

% Laser L1 kinematics
L1_0     = [20000.0, 0.0, 2000.0];
SPEED_L  = 300.0;
U_L      = -L1_0 / norm(L1_0);

% Ice sculpture cylinder
CYL_R          = 7.0;
CYL_Z_MIN      = 0.0;
CYL_Z_MAX      = 10.0;
CYL_CENTER_XY  = [0.0, 200.0];

% Drones (D1,D2,D3 only)
D = struct([]);
D(1).name = 'D1'; D(1).XY0 = [17800.0,    0.0]; D(1).Z0 = 1800.0;
D(2).name = 'D2'; D(2).XY0 = [12000.0, 1400.0]; D(2).Z0 = 1400.0;
D(3).name = 'D3'; D(3).XY0 = [ 6000.0,-3000.0]; D(3).Z0 =  700.0;

% T_fuse max per drone (must activate before ground)
for i=1:3
    D(i).T_FUSE_MAX = sqrt(2*D(i).Z0/g) - 1e-6;
end

%% ========= Parallel pool (optional) =========
if (USE_PARFOR_POINTS || USE_PARFOR_INNER) && isempty(gcp('nocreate'))
    try, parpool('threads'); catch, end
end

%% ========= 12D decision vector (re-parameterized) =========
% x = [tact1 zact1 ax1 ay1  tact2 zact2 ax2 ay2  tact3 zact3 ax3 ay3]
BOUNDS12 = zeros(12,2);
for i=1:3
    b = 4*(i-1);
    BOUNDS12(b+1,:) = [TACT_LO, TACT_HI];
    BOUNDS12(b+2,:) = [ZACT_LO, D(i).Z0-1e-4];
    BOUNDS12(b+3,:) = [X_LO, X_HI];
    BOUNDS12(b+4,:) = [Y_LO, Y_HI];
end

rng(SEED);

%% ========= Islands (main 12D L-SHADE runs) =========
bestXs = zeros(NUM_ISLANDS, 12);
bestFs = -inf(NUM_ISLANDS,1);

% Constructive seeds
seedA = seed_constructive_all(D, CYL_CENTER_XY, CYL_R, CYL_Z_MIN, CYL_Z_MAX, ...
                              L1_0, SPEED_L, U_L, g);

% Island runs
for isl=1:NUM_ISLANDS
    % per-island pbest fraction & RNG
    pbest = P_PBESTS( min(isl, numel(P_PBESTS)) );
    rng(SEED + 100*isl);

    % L-SHADE with schedules (anonymous objective wrapper supplies schedule by gen)
    obj = @(x,gen) soft_objective_12D_sched(x, D, g, R, SINK_V, ACTIVE_S, ...
        L1_0, SPEED_L, U_L, CYL_CENTER_XY, CYL_R, CYL_Z_MIN, CYL_Z_MAX, ...
        sched_at_gen(gen, GENS_MAIN, SIGMA_START, SIGMA_END, ...
            RAYS_FACE_EARLY, RAYS_FACE_LATE, DT_FAST, DT_MED, ...
            LAMBDA_START, LAMBDA_END), USE_PARFOR_POINTS);

    % Initial population (Latin Hypercube + seeds)
    NP0 = POP_INIT; NPf = POP_FINAL;
    pop0 = lhs_in_bounds(BOUNDS12, NP0);
    % Insert constructive seed(s)
    pop0(1,:) = clamp_bounds(seedA, BOUNDS12);

    % Optimize
    [xb, fb] = lshade_main(obj, pop0, BOUNDS12, GENS_MAIN, NP0, NPf, pbest, USE_PARFOR_INNER);
    bestXs(isl,:) = xb; bestFs(isl) = fb;
end

% pick best island result
[~,ibest] = max(bestFs); X0 = bestXs(ibest,:);

%% ========= Cooperative coevolution (per-drone 4D) =========
Xcc = X0;
for cyc=1:CC_CYCLES
    for d_idx=1:3
        % Build 4D bounds for this drone; keep others fixed
        B4 = BOUNDS12(4*(d_idx-1)+(1:4),:);
        % narrow pop around current (Gaussian + few random)
        center = Xcc(4*(d_idx-1)+(1:4));
        pop4 = jitter_pop(center, B4, 60, 0.15);  % 60 indivs
        obj4 = @(x4,gen) soft_objective_cc_sched(x4, Xcc, d_idx, D, g, R, SINK_V, ACTIVE_S, ...
                    L1_0, SPEED_L, U_L, CYL_CENTER_XY, CYL_R, CYL_Z_MIN, CYL_Z_MAX, ...
                    sched_at_gen(gen, 120, 1.5, 0.6, ... % faster, tighter schedule
                        RAYS_FACE_EARLY, RAYS_FACE_LATE, DT_FAST, DT_MED, 0.04, 0.0), USE_PARFOR_POINTS);
        [x4b,~] = lshade_main(obj4, pop4, B4, 120, size(pop4,1), max(24,size(pop4,1)/3), 0.2, USE_PARFOR_INNER);
        Xcc(4*(d_idx-1)+(1:4)) = x4b;
    end
end

%% ========= Short "hard" local polish (annealed, random) =========
Xhard = local_polish_hard(Xcc, D, g, R, SINK_V, ACTIVE_S, ...
            L1_0, SPEED_L, U_L, CYL_CENTER_XY, CYL_R, CYL_Z_MIN, CYL_Z_MAX, ...
            USE_PARFOR_POINTS, LOCAL_ITERS, BOUNDS12);

%% ========= Final 1 ms re-evaluation & export =========
[union, per, deriv] = evaluate_hard_plan(Xhard, D, g, R, SINK_V, ACTIVE_S, ...
    L1_0, SPEED_L, U_L, CYL_CENTER_XY, CYL_R, CYL_Z_MIN, CYL_Z_MAX, ...
    USE_PARFOR_POINTS, 0.001);

total_union = sum(union(:,2) - union(:,1), 'omitnan');

% Export Excel (result2.xlsx) in your original format
write_result_excel('result2.xlsx', D, deriv, per, union, total_union);

% Console summary
fprintf('[Final-Hard] union ≈ %.3f s\n', total_union);
for i=1:3
    fprintf('  %s: th=%.3fdeg v=%.3f td=%.3f fuse=%.3f (z=%.2f)  dur=%.3f\n', ...
        D(i).name, deriv(i).th_deg_360, deriv(i).v, deriv(i).t_drop, deriv(i).t_fuse, deriv(i).z_act, per(i).duration);
end

% Return struct
result = struct('x',Xhard,'total_union',total_union, ...
                'iv1',per(1).intervals,'iv2',per(2).intervals,'iv3',per(3).intervals, ...
                'union',union);

end % ===== end solve_problem4_singlefile =====


%% ================== Schedules & Soft objective ==================
function sc = sched_at_gen(gen, Gmax, sig0, sig1, raysEarly, raysLate, dtFast, dtMed, lam0, lam1)
t = min(1,(gen-1)/max(1,Gmax-1));
sc.sigma  = sig0 * (sig1/sig0)^(t);     % geometric decay
sc.dt     = dtFast*(dtMed/dtFast)^(t>=0.75); % switch late
% rays per face: ramp integer levels
rpf = floor( raysEarly + (raysLate - raysEarly)*t + 1e-9 );
sc.rays_per_face = max(raysEarly, min(raysLate, rpf));
sc.lambda = lam0 + (lam1 - lam0)*t;
end

function val = soft_objective_12D_sched(x, D, g, R, SINK_V, ACTIVE_S, ...
    L1_0, SPEED_L, U_L, CXY, CYL_R, ZMIN, ZMAX, sc, USE_PARFOR_POINTS)
% wrapper for 12D soft objective with current schedule
val = soft_objective_12D(x, D, g, R, SINK_V, ACTIVE_S, ...
    L1_0, SPEED_L, U_L, CXY, CYL_R, ZMIN, ZMAX, ...
    sc.sigma, sc.rays_per_face, sc.dt, sc.lambda, USE_PARFOR_POINTS);
end

function val = soft_objective_cc_sched(x4, Xfull, d_idx, D, g, R, SINK_V, ACTIVE_S, ...
    L1_0, SPEED_L, U_L, CXY, CYL_R, ZMIN, ZMAX, sc, USE_PARFOR_POINTS)
% Substitute drone d_idx block in Xfull with x4 then score
X = Xfull;
X(4*(d_idx-1)+(1:4)) = x4;
val = soft_objective_12D(X, D, g, R, SINK_V, ACTIVE_S, ...
    L1_0, SPEED_L, U_L, CXY, CYL_R, ZMIN, ZMAX, ...
    sc.sigma, sc.rays_per_face, sc.dt, sc.lambda, USE_PARFOR_POINTS);
end

function val = soft_objective_12D(x, D, g, R, SINK_V, ACTIVE_S, ...
    L1_0, SPEED_L, U_L, CXY, CYL_R, ZMIN, ZMAX, ...
    sigma_d, rays_per_face, dt, lambda_overlap, USE_PARFOR_POINTS)
% Soft surrogate:
% - distance margin smoothed by logistic with scale sigma_d
% - soft-AND across rays: product of c_k(t)
% - soft-OR across drones: 1 - product(1 - c_i(t))
% - small overlap penalty lambda * \int sum_{i<j} c_i c_j dt
% - multi-fidelity: rays_per_face (2 faces), dt

% Unpack 12D
x = clamp_bounds(x, build_bounds_from_D(D));
[t1,z1,ax1,ay1, t2,z2,ax2,ay2, t3,z3,ax3,ay3] = unpack12_soft(x);

% Derived motion variables with repair
S1 = derive_and_repair(D(1), t1, z1, [ax1,ay1], g);
S2 = derive_and_repair(D(2), t2, z2, [ax2,ay2], g);
S3 = derive_and_repair(D(3), t3, z3, [ax3,ay3], g);

if ~(S1.feasible && S2.feasible && S3.feasible)
    val = -1e9; % infeasible after repair (rare)
    return;
end

% Global time grid
t0 = min([S1.t_act, S2.t_act, S3.t_act]);
t1max = max([S1.t_stop, S2.t_stop, S3.t_stop]);
if ~(isfinite(t0) && isfinite(t1max)) || t1max<=t0
    val = -1e9;
    return;
end
ts = (t0:dt:t1max).';  T = numel(ts);

% Cylinder face samples
CPTS = cylinder_face_samples(rays_per_face, CXY, CYL_R, ZMIN, ZMAX);

% Coverage signals c_i(t)
c1 = soft_cover_signal(ts, S1, L1_0, SPEED_L, U_L, CPTS, R, sigma_d);
c2 = soft_cover_signal(ts, S2, L1_0, SPEED_L, U_L, CPTS, R, sigma_d);
c3 = soft_cover_signal(ts, S3, L1_0, SPEED_L, U_L, CPTS, R, sigma_d);

% Soft union and overlap penalty
u = 1 - (1-c1).*(1-c2).*(1-c3);
overlap = c1.*c2 + c1.*c3 + c2.*c3;

val = trapz(ts, u) - lambda_overlap * trapz(ts, overlap);
if ~isfinite(val), val = -1e9; end
end


%% ================== Geometry & Derived variables ==================
function S = derive_and_repair(Di, t_act, z_act, Pxy, g)
% Derive (and repair if needed) v, theta, fuse, t_drop and time window
S = struct('feasible',true);
% z_act bounds
z_act = min(max(z_act, 1e-3), Di.Z0-1e-6);
% fuse from z_act
t_fuse = sqrt( max(0, 2*(Di.Z0 - z_act)/g) );
% ensure t_act >= t_fuse + eps
if t_act <= t_fuse
    t_act = t_fuse + 0.05;
end
% speed from distance / t_act
delta = Pxy - Di.XY0;
dist  = hypot(delta(1), delta(2));
v = dist / max(1e-9, t_act);
% Repair for v bounds [70,140]
if v < 70
    if dist < 1e-9
        % move tiny step along +x from start
        delta = [70*t_act, 0]; dist = norm(delta);
    else
        scale = 70 / max(1e-9, v);
        delta = delta * scale; dist = norm(delta);
    end
    v = 70;
elseif v > 140
    if dist < 1e-9
        delta = [140*t_act, 0]; dist = norm(delta);
    else
        scale = 140 / v;
        delta = delta * scale; dist = norm(delta);
    end
    v = 140;
end
Pxy = Di.XY0 + delta;

% recompute heading, drop time
theta   = atan2(delta(2), delta(1));
t_drop  = t_act - t_fuse;
if t_drop < 0
    % push act time forward
    t_act = t_fuse + 0.05; t_drop = 0.05;
    v = dist / t_act;
    if v > 140
        % last-resort clamp
        v = 140;
        dist_new = v*t_act; delta = delta * min(1, dist_new/max(1e-9,dist));
        Pxy = Di.XY0 + delta;
        theta = atan2(delta(2), delta(1));
    end
end

% time window of effectiveness
t_stop = t_act + min(20.0, z_act/3.0);

S.t_act = t_act; S.z_act = z_act; S.Pxy = Pxy;
S.t_fuse = t_fuse; S.t_drop = t_drop; S.v = v; S.theta = theta;
S.t_stop = t_stop; S.feasible = isfinite(t_act) && isfinite(t_stop) && t_stop>t_act;
end

function CPTS = cylinder_face_samples(n, center_xy, R, zmin, zmax)
angs = linspace(0, 2*pi, n+1); angs(end) = [];
CPTS = zeros(2*n,3);
for i=1:n
    x = center_xy(1) + R*cos(angs(i));
    y = center_xy(2) + R*sin(angs(i));
    CPTS(i,:)   = [x, y, zmin];
    CPTS(i+n,:) = [x, y, zmax];
end
end

function L = L1_pos_vec(ts, L1_0, SPEED_L, U_L)
ts = ts(:);
% 兼容无隐式扩展的版本
L = bsxfun(@plus, L1_0, SPEED_L * bsxfun(@times, ts, U_L));
end

function c = soft_cover_signal(ts, S, L1_0, SPEED_L, U_L, CPTS, R, sigma_d)
% logistic soft cover: product over rays of sigma((R - d)/sigma_d)
T = numel(ts);
% smoke center trajectory (xy fixed; z sinks only during active window)
P = [S.Pxy(1)*ones(T,1), S.Pxy(2)*ones(T,1), S.z_act - 3.0*(ts - S.t_act)];
% only valid between [t_act, t_stop]
mask = (ts>=S.t_act) & (ts<=S.t_stop);
P(~mask,3) = +Inf;  % force large distance when not active

L = L1_pos_vec(ts, L1_0, SPEED_L, U_L); % T x 3
K = size(CPTS,1);
logc = zeros(T,1);  % accumulate log(sigmoid)

for k=1:K
    Spt = CPTS(k,:);
    AB  = bsxfun(@minus, Spt, L);
    AP  = P - L;
    ab2 = sum(AB.^2, 2);
    dotp= sum(AP.*AB, 2);
    tau = max(0, min(1, dotp ./ max(ab2, eps)));
    closest = L + AB.*tau;
    d = sqrt(sum((P - closest).^2, 2));
    m = (R - d)./max(1e-6, sigma_d);
    % log-sigmoid stable
    logc = logc + (-softplus(-m)); % log(sigmoid(m)) = -softplus(-m)
end

c = exp(logc);             % product of sigmoids
c(~mask) = 0;              % inactive times => no cover
c = min(max(c,0),1);       % clamp
end

function y = softplus(x)
y = log1p(exp(-abs(x))) + max(x,0);
end


%% ================== Hard objective & export ==================
function [union, per, deriv] = evaluate_hard_plan(X, D, g, R, SINK_V, ACTIVE_S, ...
    L1_0, SPEED_L, U_L, CXY, CYL_R, ZMIN, ZMAX, USE_PARFOR_POINTS, dt)

% —— 预分配，避免“不同结构体字段”问题 —— %
per   = repmat(struct('intervals', zeros(0,2), 'duration', 0), 1, 3);
deriv = repmat(struct('v',[], 'theta',[], 't_drop',[], 't_fuse',[], ...
                      't_act',[], 'z_act',[], 'th_deg_360',[], ...
                      'P_drop',[], 'P_act',[]), 1, 3);

% 逐无人机计算
for i=1:3
    [t_act, z_act, ax, ay] = deal(X(4*(i-1)+1), X(4*(i-1)+2), X(4*(i-1)+3), X(4*(i-1)+4));
    S = derive_and_repair(D(i), t_act, z_act, [ax,ay], g);

    [ivs, ~] = single_smoke_intervals_exact(D(i), S.theta, S.v, S.t_drop, S.t_fuse, ...
        g, R, SINK_V, ACTIVE_S, L1_0, SPEED_L, U_L, ...
        CXY, CYL_R, ZMIN, ZMAX, dt, USE_PARFOR_POINTS);

    per(i).intervals = ivs;
    per(i).duration  = sum(ivs(:,2)-ivs(:,1), 'omitnan');

    % pack_deriv 返回的字段集合与上面的 deriv 预分配一致
    deriv(i) = pack_deriv(D(i), S, CXY, SPEED_L, U_L, g);
end

% 合并区间
union = merge_intervals({per(1).intervals, per(2).intervals, per(3).intervals});
end

function d = pack_deriv(Di, S, CXY, SPEED_L, U_L, g)
d.v = S.v; d.theta = S.theta; d.t_drop = S.t_drop; d.t_fuse = S.t_fuse;
d.t_act = S.t_act; d.z_act = S.z_act;
d.th_deg_360 = mod(S.theta*180/pi, 360.0);
% points
u = [cos(S.theta), sin(S.theta)];
drop = [Di.XY0 + S.v*S.t_drop*u, Di.Z0];
act  = [Di.XY0 + S.v*S.t_act*u,  S.z_act];
d.P_drop = drop; d.P_act = act;
end

function [intervals, info] = single_smoke_intervals_exact(Di, theta, v, t_drop, t_fuse, ...
    g, R, SINK_V, ACTIVE_S, L1_0, SPEED_L, U_L, CXY, CYL_R, ZMIN, ZMAX, dt, USE_PARFOR_POINTS)
% Exact robust 16-point occlusion (8 per face), event-driven
intervals = zeros(0,2); info = struct();
if ~(v>=70 && v<=140) || t_drop<0 || ~(t_fuse>=0 && t_fuse<=sqrt(2*Di.Z0/g))
    return;
end
t_act = t_drop + t_fuse;
z_act = Di.Z0 - 0.5*g*(t_fuse^2); if z_act<=0, return; end
t_end = t_act + min(ACTIVE_S, z_act/SINK_V); if t_end<=t_act, return; end
u = [cos(theta), sin(theta)];
P_act_xy = Di.XY0 + v*t_act*u;

CPTS = cylinder_face_samples(8, CXY, CYL_R, ZMIN, ZMAX); % 16 rays
ts = (t_act:dt:t_end).';
vals = occlusion_margin_vec(ts, P_act_xy, z_act, t_act, ...
    L1_0, SPEED_L, U_L, CPTS, R, USE_PARFOR_POINTS);

inside = (vals<=0);
if ~any(inside), return; end
edges = diff([0; inside; 0]);
starts = find(edges==1);
ends   = find(edges==-1)-1;
K = numel(starts);
intervals = zeros(K,2);
for k=1:K
    i0 = starts(k); i1 = ends(k);
    a = ts(i0); b = ts(i1);
    % refine boundaries
    a = refine_zero(a, max(ts(1), a-dt), P_act_xy, z_act, t_act, ...
        L1_0, SPEED_L, U_L, CPTS, R);
    b = refine_zero(b, min(ts(end), b+dt), P_act_xy, z_act, t_act, ...
        L1_0, SPEED_L, U_L, CPTS, R);
    intervals(k,:) = [a,b];
end
% Filter tiny
dur = intervals(:,2)-intervals(:,1);
intervals = intervals(dur>=1e-3,:);
end

function vals = occlusion_margin_vec(ts, P_act_xy, z_act, t_act, ...
    L1_0, SPEED_L, U_L, CPTS, R, USE_PARFOR_POINTS)
T = numel(ts);
L = L1_pos_vec(ts, L1_0, SPEED_L, U_L);
P = [ P_act_xy(1)*ones(T,1), P_act_xy(2)*ones(T,1), ...
      z_act - 3.0*(ts - t_act) ];
K = size(CPTS,1);
dmax = -inf(T,1);
if USE_PARFOR_POINTS
    D = -inf(T,K);
    parfor k=1:K
        S = CPTS(k,:);
        AB = bsxfun(@minus, S, L);
        AP = P - L;
        ab2 = sum(AB.^2, 2);
        dotp= sum(AP.*AB, 2);
        tau = max(0, min(1, dotp ./ max(ab2, eps)));
        closest = L + AB.*tau;
        d = sqrt(sum((P - closest).^2, 2));
        D(:,k) = d;
    end
    dmax = max(D, [], 2);
else
    for k=1:K
        S = CPTS(k,:);
        AB = bsxfun(@minus, S, L); AP = P - L;
        ab2 = sum(AB.^2, 2);
        dotp= sum(AP.*AB, 2);
        tau = max(0, min(1, dotp ./ max(ab2, eps)));
        closest = L + AB.*tau;
        d = sqrt(sum((P - closest).^2, 2));
        dmax = max(dmax, d);
    end
end
vals = dmax - R;
end

function tc = refine_zero(t, tnb, P_act_xy, z_act, t_act, ...
    L1_0, SPEED_L, U_L, CPTS, R)
a = min(t, tnb); b = max(t, tnb);
fa = occlusion_margin_vec(a, P_act_xy, z_act, t_act, ...
    L1_0, SPEED_L, U_L, CPTS, R, false);
fb = occlusion_margin_vec(b, P_act_xy, z_act, t_act, ...
    L1_0, SPEED_L, U_L, CPTS, R, false);
for k=1:25
    m = 0.5*(a+b);
    fm = occlusion_margin_vec(m, P_act_xy, z_act, t_act, ...
        L1_0, SPEED_L, U_L, CPTS, R, false);
    if fa*fm<=0, b=m; fb=fm; else, a=m; fa=fm; end
    if (b-a)<=1e-3, break; end
end
tc = 0.5*(a+b);
end

function iv = merge_intervals(list)
arr = [];
for i=1:numel(list)
    A = list{i}; if ~isempty(A), arr=[arr; A]; end %#ok<AGROW>
end
if isempty(arr), iv=zeros(0,2); return; end
arr = sortrows(arr,1);
iv = arr(1,:);
for i=2:size(arr,1)
    s=arr(i,1); e=arr(i,2);
    if s<=iv(end,2)+1e-9, iv(end,2)=max(iv(end,2),e);
    else, iv(end+1,:)=[s,e]; %#ok<AGROW>
    end
end
end

function write_result_excel(filename, D, deriv, per, union, total_union)
headers = { ...
    'UAV ID', 'UAV Flight Direction(°)', 'UAV Flight Speed (m/s)', ...
    'x-coordinate of Flare Deployment Point (m)', ...
    'y-coordinate of Flare Deployment Point (m)', ...
    'z-coordinate of Flare Deployment Point (m)', ...
    'x-coordinate of Flare Detonation Point (m)', ...
    'y-coordinate of Flare Detonation Point (m)', ...
    'z-coordinate of Flare Detonation Point (m)', ...
    'Effective Obscuration Duration (s)'};
rows = cell(3,10);
for i=1:3
    rows{i,1}  = D(i).name;
    rows{i,2}  = deriv(i).th_deg_360;
    rows{i,3}  = deriv(i).v;
    rows{i,4}  = deriv(i).P_drop(1);
    rows{i,5}  = deriv(i).P_drop(2);
    rows{i,6}  = deriv(i).P_drop(3);
    rows{i,7}  = deriv(i).P_act(1);
    rows{i,8}  = deriv(i).P_act(2);
    rows{i,9}  = deriv(i).P_act(3);
    rows{i,10} = per(i).duration;
end
try, delete(filename); catch, end
writecell([headers; rows], filename, 'Sheet','Table');

plan_tbl = table( ...
    deriv(1).theta, deriv(1).th_deg_360, deriv(1).v, deriv(1).t_drop, deriv(1).t_fuse, deriv(1).t_act, deriv(1).z_act, per(1).duration, ...
    deriv(2).theta, deriv(2).th_deg_360, deriv(2).v, deriv(2).t_drop, deriv(2).t_fuse, deriv(2).t_act, deriv(2).z_act, per(2).duration, ...
    deriv(3).theta, deriv(3).th_deg_360, deriv(3).v, deriv(3).t_drop, deriv(3).t_fuse, deriv(3).t_act, deriv(3).z_act, per(3).duration, ...
    total_union, ...
    'VariableNames', { ...
        'th1_rad','th1_deg_360','v1','td1','f1','tact1','zact1','G1_duration', ...
        'th2_rad','th2_deg_360','v2','td2','f2','tact2','zact2','G2_duration', ...
        'th3_rad','th3_deg_360','v3','td3','f3','tact3','zact3','G3_duration', ...
        'total_union_s'});
writetable(plan_tbl, filename, 'Sheet','Plan', 'WriteMode','overwritesheet');

g_tbl = table( ...
    [deriv(1).P_drop(1); deriv(2).P_drop(1); deriv(3).P_drop(1)], ...
    [deriv(1).P_drop(2); deriv(2).P_drop(2); deriv(3).P_drop(2)], ...
    [deriv(1).P_drop(3); deriv(2).P_drop(3); deriv(3).P_drop(3)], ...
    [deriv(1).P_act(1);  deriv(2).P_act(1);  deriv(3).P_act(1)],  ...
    [deriv(1).P_act(2);  deriv(2).P_act(2);  deriv(3).P_act(2)],  ...
    [deriv(1).P_act(3);  deriv(2).P_act(3);  deriv(3).P_act(3)],  ...
    'VariableNames', {'drop_x','drop_y','drop_z','act_x','act_y','act_z'});
writetable(g_tbl, filename, 'Sheet','Drone 1~3', 'WriteMode','overwritesheet');

write_interval_sheet(per(1).intervals, 'D1_intervals', filename);
write_interval_sheet(per(2).intervals, 'D2_intervals', filename);
write_interval_sheet(per(3).intervals, 'D3_intervals', filename);
write_interval_sheet(union, 'Union', filename);
end

function write_interval_sheet(ivs, sheetname, filename)
if isempty(ivs)
    T = table([],[],[], 'VariableNames',{'start_s','end_s','duration_s'});
else
    T = table(ivs(:,1),ivs(:,2),ivs(:,2)-ivs(:,1), 'VariableNames',{'start_s','end_s','duration_s'});
end
writetable(T, filename, 'Sheet',sheetname, 'WriteMode','overwritesheet');
end


%% ================== L-SHADE (main) ==================
function [x_best, f_best] = lshade_main(obj_sched, pop0, BOUNDS, Gmax, NP0, NPf, pbest_frac, USE_PARFOR_INNER)
% obj_sched(x, gen) -> scalar (maximize)
[N, D] = size(pop0);
pop = pop0; fit = zeros(N,1);
% evaluate gen=1
for i=1:N, fit(i) = obj_sched(pop(i,:), 1); end
[~,ib] = max(fit); x_best = pop(ib,:); f_best = fit(ib);

muF = 0.7; muCR = 0.6; archive = zeros(0,D);
for gen = 1:Gmax
    % linearly reduce population size
    NP = round(NP0 - (NP0 - NPf)*(gen-1)/max(1,Gmax-1));
    if size(pop,1) > NP
        [~,idx] = sort(fit,'descend'); pop = pop(idx(1:NP),:); fit = fit(idx(1:NP));
    end
    N = size(pop,1);

    % pbest selection pool
    pcount = max(2, round(pbest_frac*N));
    [~,rank] = sort(fit,'descend');
    pset = rank(1:pcount);

    trials = zeros(N,D); F_hist = []; CR_hist = [];
    for i=1:N
        xi = pop(i,:);
        Fi  = sample_cauchy(muF, 0.1); Fi = min(Fi, 1.0);
        CRi = min(1.0, max(0.0, muCR + 0.1*randn()));
        pidx = pset(randi(pcount));
        xp = pop(pidx,:);
        % select r1 from pop\{i,pidx}
        r1 = randi_except(N, [i, pidx]); xr1 = pop(r1,:);
        % r2 from pop+archive
        if ~isempty(archive) && rand < 0.5
            xr2 = archive(randi(size(archive,1)),:);
        else
            r2 = randi_except(N, [i, pidx, r1]); xr2 = pop(r2,:);
        end
        vi = xi + Fi*(xp - xi) + Fi*(xr1 - xr2);  % current-to-pbest/1
        ui = xi; jrand = randi(D);
        for j=1:D
            if (rand < CRi) || (j==jrand), ui(j) = vi(j); end
        end
        ui = wrap_and_clamp(ui, BOUNDS);
        trials(i,:) = ui;
        meta(i).Fi = Fi; meta(i).CRi = CRi; %#ok<AGROW>
    end

    fvals = zeros(N,1);
    if USE_PARFOR_INNER && ~isempty(gcp('nocreate'))
        parfor i=1:N
            fvals(i) = obj_sched(trials(i,:), gen);
        end
    else
        for i=1:N
            fvals(i) = obj_sched(trials(i,:), gen);
        end
    end

    new_pop = pop; new_fit = fit;
    for i=1:N
        if fvals(i) >= fit(i)
            new_pop(i,:) = trials(i,:); new_fit(i) = fvals(i);
            archive(end+1,:) = pop(i,:); %#ok<AGROW>
            F_hist(end+1)  = meta(i).Fi; %#ok<AGROW>
            CR_hist(end+1) = meta(i).CRi; %#ok<AGROW>
        end
    end
    pop = new_pop; fit = new_fit;

    if size(archive,1) > NP0
        archive = archive(randperm(size(archive,1), NP0), :);
    end

    % Success-history updates (Lehmer mean for F)
    if ~isempty(F_hist)
        F_arr = F_hist(:);
        muF = (sum(F_arr.^2) / max(sum(F_arr), eps))*0.9 + 0.1*muF;
        muCR = 0.9*muCR + 0.1*mean(CR_hist);
    end

    [cur_best, ib] = max(fit);
    if cur_best > f_best + 1e-9
        f_best = cur_best; x_best = pop(ib,:);
    end
end
end

function val = sample_cauchy(mu, scale)
val = -1;
while val <= 0
    val = mu + scale * tan(pi*(rand - 0.5));
end
end

function r = randi_except(n, exclude)
cand = randi(n);
while any(cand == exclude)
    cand = randi(n);
end
r = cand;
end


%% ================== Local hard polish ==================
function Xbest = local_polish_hard(X0, D, g, R, SINK_V, ACTIVE_S, ...
    L1_0, SPEED_L, U_L, CXY, CYL_R, ZMIN, ZMAX, USE_PARFOR_POINTS, iters, BOUNDS12)
Xbest = clamp_bounds(X0, BOUNDS12);
[Ubest, ~] = evaluate_hard_plan(Xbest, D, g, R, SINK_V, ACTIVE_S, ...
    L1_0, SPEED_L, U_L, CXY, CYL_R, ZMIN, ZMAX, USE_PARFOR_POINTS, 0.001);
fbest = sum(Ubest(:,2)-Ubest(:,1));
T = 0.25; sig = [0.5, 5.0, 30.0, 30.0]; % std per var (tact,zact,ax,ay)
for it=1:iters
    Xc = Xbest;
    for d=1:3
        idx = 4*(d-1)+(1:4);
        Xc(idx) = Xc(idx) + sig .* randn(1,4);
    end
    Xc = clamp_bounds(Xc, BOUNDS12);
    [U, ~] = evaluate_hard_plan(Xc, D, g, R, SINK_V, ACTIVE_S, ...
        L1_0, SPEED_L, U_L, CXY, CYL_R, ZMIN, ZMAX, USE_PARFOR_POINTS, 0.001);
    fc = sum(U(:,2)-U(:,1));
    if (fc > fbest) || (rand < exp((fc - fbest)/max(1e-9, T)))
        Xbest = Xc; fbest = fc;
    end
    T = T*0.996; sig = sig*0.997;
end
end


%% ================== Seeds & Utilities ==================
function Xseed = seed_constructive_all(D, CXY, CYL_R, ZMIN, ZMAX, L1_0, SPEED_L, U_L, g)
% Constructive seeds per drone via closest-point guidance
Xseed = zeros(1,12);
t_grid = linspace(2.0, 18.0, 9);   % early activation tends to be best
for i=1:3
    best = []; bestv = -inf;
    for t_act = t_grid
        L = L1_0 + SPEED_L*(t_act*U_L);
        S_star = closest_point_on_cylinder(L, CXY, CYL_R, ZMIN, ZMAX);
        dz = S_star(3) - L(3);
        z_list = linspace(0.6*D(i).Z0, 0.95*D(i).Z0, 6);
        for z_act = z_list
            tf = sqrt( max(0, 2*(D(i).Z0 - z_act)/g) );
            if tf>=sqrt(2*D(i).Z0/g), continue; end
            if abs(dz) < 1e-9, continue; end
            s = (z_act - L(3))/dz; if s<0 || s>1, continue; end
            Q = L + s*(S_star - L);
            Pxy = Q(1:2);
            v = norm(Pxy - D(i).XY0)/t_act;
            if v<70 || v>140, continue; end
            sc = -abs(v-100);  % mild preference near mid-speed
            if sc > bestv, bestv=sc; best=[t_act, z_act, Pxy]; end
        end
    end
    if isempty(best)
        % fallback toward origin-ish
        theta = atan2(CXY(2)-D(i).XY0(2), CXY(1)-D(i).XY0(1));
        t_act = 6.0; z_act = 0.9*D(i).Z0;
        Pxy = D(i).XY0 + (100*t_act)*[cos(theta), sin(theta)];
        best = [t_act, z_act, Pxy];
    end
    Xseed(4*(i-1)+(1:4)) = best;
end
end

function S = closest_point_on_cylinder(P, CXY, R, zmin, zmax)
x=P(1); y=P(2); z=P(3);
wx = x - CXY(1); wy = y - CXY(2);
rxy = hypot(wx, wy);
if rxy < 1e-12
    lat_x = CXY(1)+R; lat_y=CXY(2);
else
    lat_x = CXY(1)+(wx/rxy)*R; lat_y=CXY(2)+(wy/rxy)*R;
end
lat_z = min(zmax, max(zmin, z));
Plat = [lat_x, lat_y, lat_z];
if rxy <= R, top_x=x; top_y=y;
else, top_x=CXY(1)+(wx/rxy)*R; top_y=CXY(2)+(wy/rxy)*R;
end
Ptop = [top_x, top_y, zmax]; Pbot=[top_x, top_y, zmin];
d = [norm(P-Plat), norm(P-Ptop), norm(P-Pbot)];
[~,idx]=min(d); S = [Plat;Ptop;Pbot]; S = S(idx,:);
end

function [t1,z1,ax1,ay1, t2,z2,ax2,ay2, t3,z3,ax3,ay3] = unpack12_soft(x)
t1=x(1); z1=x(2); ax1=x(3); ay1=x(4);
t2=x(5); z2=x(6); ax2=x(7); ay2=x(8);
t3=x(9); z3=x(10); ax3=x(11); ay3=x(12);
end

function B = build_bounds_from_D(D)
B = zeros(12,2);
for i=1:3
    b = 4*(i-1);
    B(b+1,:) = [0.5, 65.0];
    B(b+2,:) = [5.0, D(i).Z0-1e-4];
    B(b+3,:) = [-5000, 20000];
    B(b+4,:) = [-10000, 10000];
end
end

function X = wrap_and_clamp(X, B)
% no periodic vars here; just clamp
for j=1:numel(X)
    X(j) = min(B(j,2), max(B(j,1), X(j)));
end
end

function X = clamp_bounds(X, B)
for j=1:numel(X)
    X(j) = min(B(j,2), max(B(j,1), X(j)));
end
end

function M = lhs_in_bounds(B, N)
D = size(B,1);
M = zeros(N,D);
for j=1:D
    lo = B(j,1); hi=B(j,2);
    cut = linspace(0,1,N+1);
    u = rand(1,N);
    pts = cut(1:N) + u.*(cut(2:end)-cut(1:N));
    pts = pts(randperm(N));
    M(:,j) = lo + pts*(hi-lo);
end
end

function P = jitter_pop(center, B, N, frac)
D = numel(center);
P = zeros(N,D);
sig = frac*(B(:,2)-B(:,1))';
for i=1:N
    x = center + sig.*randn(1,D);
    P(i,:) = clamp_bounds(x,B);
end
% add a few random for diversity
M = lhs_in_bounds(B, max(0, round(0.25*N)));
if ~isempty(M)
    take = min(size(M,1), N);
    P(1:take,:) = M(1:take,:);
end
end
