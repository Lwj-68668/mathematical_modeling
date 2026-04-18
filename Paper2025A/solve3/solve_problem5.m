function results = solve_problem5(D1_override)
% 问题5求解器 (重构版): 利用5架无人机，每架至多3枚弹，实施对M1, M2, M3的干扰。
% 采用任务分解策略：
% - 任务1 (可选): FY1 (3弹) -> M1 (使用固定策略)
% - 任务2: FY4, FY2 (各3弹) -> M2 (优化)
% - 任务3: FY3, FY5 (各3弹) -> M3 (优化)

if nargin < 1, D1_override = []; end

%% 1. 初始化与配置
params = utils.define_constants();
xlsfile = 'result3.xlsx';

% 优化参数
OPT_RESTARTS = 6;
OPT_GENS = 320;
OPT_POP = 220;
USE_PARFOR_RESTART = true;
USE_PARFOR_INNER = false;

if (USE_PARFOR_RESTART || params.USE_PARFOR_POINTS) && isempty(gcp('nocreate'))
    try, parpool('threads'); catch, end
end

final_results = {};

%% 2. 执行任务
% --- 任务1: FY1 -> M1 (固定策略) ---
if ~isempty(D1_override)
    fprintf('\n处理 FY1 拦截 M1 的固定策略\n');
    task1_result = process_fixed_d1_plan(D1_override, params);
    final_results{end+1} = task1_result;
else
    fprintf('\n跳过\n');
end

% --- 任务2: FY4, FY2 -> M2 ---
fprintf('\n优化 FY4, FY2拦截 M2\n');
task2_drones = [params.Drones(4), params.Drones(2)];
task2_missile_idx = 2;
[x_best2, f_best2] = optimize_two_drones(task2_drones, task2_missile_idx, params, OPT_POP, OPT_GENS, OPT_RESTARTS, USE_PARFOR_INNER);
fprintf('[任务2完成] 拦截M2的最优总遮蔽时长 ≈ %.4f s\n', f_best2);
final_results{end+1} = format_task_result(x_best2, task2_drones, task2_missile_idx);

% --- 任务3: FY3, FY5 -> M3 ---
fprintf('\n优化 FY3, FY5 拦截 M3\n');
task3_drones = [params.Drones(3), params.Drones(5)];
task3_missile_idx = 3;
[x_best3, f_best3] = optimize_two_drones(task3_drones, task3_missile_idx, params, OPT_POP, OPT_GENS, OPT_RESTARTS, USE_PARFOR_INNER);
fprintf('拦截M3的最优总遮蔽时长 : %.4f s\n', f_best3);
final_results{end+1} = format_task_result(x_best3, task3_drones, task3_missile_idx);

%% 3. 汇总并导出最终结果
fprintf('\n汇总结果并导出到 %s \n', xlsfile);
utils.export_result3(xlsfile, final_results, params);
results = final_results;
end

% 辅助函数
function [x_best, f_best] = optimize_two_drones(drones, missile_idx, params, POP, GENS, RESTARTS, use_parfor)
    BOUNDS = zeros(16, 2);
    for p = 1:2
        base = 8*(p-1);
        BOUNDS(base+1, :) = [-pi, +pi];
        BOUNDS(base+2, :) = [params.V_DRONE_MIN, params.V_DRONE_MAX];
        for k = 1:3
            BOUNDS(base+2*k+1, :) = [0.0, params.T_DROP_MAX];
            BOUNDS(base+2*k+2, :) = [0.05, drones(p).T_FUSE_MAX];
        end
    end
    
    obj_fun = @(x) objective_16D(wrap_bounds_16D(x, drones, params), drones, missile_idx, params);
    
    resultsX = cell(RESTARTS, 1);
    resultsF = zeros(RESTARTS, 1);
    
    parfor r = 1:RESTARTS
        [xr, fr] = run_one_restart_16D(r, BOUNDS, drones, missile_idx, params, POP, GENS, obj_fun, use_parfor);
        resultsX{r} = xr; resultsF(r) = fr;
    end
    
    [f_best, ib] = max(resultsF);
    x_best = resultsX{ib};
end

function [x_best, f_best] = run_one_restart_16D(seed, BOUNDS, drones, missile_idx, params, POP, GENS, obj_fun, use_parfor)
    fprintf('    [任务 M%d] 开始第 %d 次重启优化...\n', missile_idx, seed);
    rng(30000 + seed);
    
    seed_base = zeros(1, 16);
    for p = 1:2, seed_base(8*(p-1)+(1:8)) = utils.seed_single_for_laser(drones(p), missile_idx, params); end
    seedA = seed_base;
    seedB = seed_base; for p=1:2, b=8*(p-1); seedB(b+3:2:b+7) = min(params.T_DROP_MAX, seedB(b+3:2:b+7) + [2, 5, 8]); end
    seedC = seed_base; for p=1:2, b=8*(p-1); seedC(b+3:2:b+7) = max(0, seedC(b+3:2:b+7) - [4, 1.5, 0.5]); end
    seedD = seed_base; b2=8; seedD(b2+3:2:b2+7) = min(params.T_DROP_MAX, seedD(b2+3:2:b2+7) + [1.2, 2.2, 3.0]);

    [pop, fit, muF, muCR, archive] = utils.jade_init(BOUNDS, POP, obj_fun, use_parfor);
    pop(1,:) = wrap_bounds_16D(seedA, drones, params); fit(1) = obj_fun(pop(1,:));
    if POP>=4
        pop(2,:)=wrap_bounds_16D(seedB,drones,params); fit(2)=obj_fun(pop(2,:));
        pop(3,:)=wrap_bounds_16D(seedC,drones,params); fit(3)=obj_fun(pop(3,:));
        pop(4,:)=wrap_bounds_16D(seedD,drones,params); fit(4)=obj_fun(pop(4,:));
    end

    for g = 1:GENS
        [pop, fit, muF, muCR, archive] = utils.jade_ask(pop, fit, muF, muCR, archive, BOUNDS, obj_fun, use_parfor);
        if mod(g, 50) == 0
            fprintf('      [重启 %d] 第 %d/%d 代, 当前最优: %.4f s\n', seed, g, GENS, max(fit));
        end
    end
    [~, ib] = max(fit);
    x_r = pop(ib, :);
    
    [x_best, f_best] = local_refine_16D(x_r, drones, params, obj_fun);
    fprintf('    [任务 M%d] 第 %d 次重启完成, 最优值: %.4f s\n', missile_idx, seed, f_best);
end

function val = objective_16D(x, drones, missile_idx, params)
    ivs = cell(6, 1);
    for p = 1:2
        base = 8*(p-1);
        theta = x(base+1); v = x(base+2);
        td = [x(base+3), x(base+5), x(base+7)];
        tf = [x(base+4), x(base+6), x(base+8)];
        for k = 1:3
            ivs{(p-1)*3 + k} = utils.get_single_smoke_intervals(drones(p), theta, v, td(k), tf(k), missile_idx, params, params.DT_EVAL);
        end
    end
    union_iv = utils.merge_intervals(ivs);
    val = sum(union_iv(:, 2) - union_iv(:, 1));
end

function x = wrap_bounds_16D(x, drones, params)
    for p = 1:2
        base = 8*(p-1);
        x(base+1) = mod(x(base+1) + pi, 2*pi) - pi;
        x(base+2) = min(params.V_DRONE_MAX, max(params.V_DRONE_MIN, x(base+2)));
        
        td = [x(base+3); x(base+5); x(base+7)];
        tf = [x(base+4); x(base+6); x(base+8)];
        
        pairs = [td, tf];
        [~, ord] = sort(pairs(:, 1));
        pairs = pairs(ord, :);
        
        [a,b,c] = utils.enforce_sorted_times(pairs(1,1), pairs(2,1), pairs(3,1), params.T_DROP_MAX, params.T_DROP_GAP_MIN);
        pairs(1,1)=a; pairs(2,1)=b; pairs(3,1)=c;
        
        x(base+3)=pairs(1,1); x(base+4)=min(drones(p).T_FUSE_MAX, max(0.05, pairs(1,2)));
        x(base+5)=pairs(2,1); x(base+6)=min(drones(p).T_FUSE_MAX, max(0.05, pairs(2,2)));
        x(base+7)=pairs(3,1); x(base+8)=min(drones(p).T_FUSE_MAX, max(0.05, pairs(3,2)));
    end
end

function [x_best, f_best] = local_refine_16D(x0, drones, params, obj_fun)
    x_best = wrap_bounds_16D(x0, drones, params);
    f_best = obj_fun(x_best);
    T = 0.30; sigma = repmat([0.012, 1.2, 0.8, 0.25], 1, 4);
    
    for it = 1:480
        cand = x_best; r = rand;
        if r < 0.45, cand = cand + sigma .* randn(1,16);
        elseif r < 0.75, p=randi(2); base=8*(p-1); cand(base+[3,5,7])=cand(base+[3,5,7])+0.6*randn;
        elseif r < 0.93, p=randi(2); base=8*(p-1); cand(base+[4,6,8])=cand(base+[4,6,8])+0.15*randn;
        else, p=randi(2); base=8*(p-1); cand(base+1)=cand(base+1)+0.006*randn; cand(base+2)=cand(base+2)+0.8*randn; end
        
        cand = wrap_bounds_16D(cand, drones, params);
        f_cand = obj_fun(cand);
        if (f_cand > f_best) || (rand < exp((f_cand - f_best)/max(1e-9, T)))
            x_best = cand; f_best = f_cand;
        end
        T = T * 0.996; sigma = sigma * 0.997;
    end
end

function task_result = format_task_result(x_best, drones, missile_idx)
    task_result.missile_idx = missile_idx;
    task_result.drones = drones;
    
    drone1_res.theta = x_best(1); drone1_res.v = x_best(2);
    drone1_res.td = [x_best(3), x_best(5), x_best(7)];
    drone1_res.tf = [x_best(4), x_best(6), x_best(8)];
    
    drone2_res.theta = x_best(9); drone2_res.v = x_best(10);
    drone2_res.td = [x_best(11), x_best(13), x_best(15)];
    drone2_res.tf = [x_best(12), x_best(14), x_best(16)];
    
    task_result.x_drone = {drone1_res, drone2_res};
end

function task_result = process_fixed_d1_plan(D1_override, params)
    drone = params.Drones(1);
    if ~isstruct(D1_override) || ~isfield(D1_override, 'theta') || numel(D1_override.td)~=3
        warning('D1_override 结构无效，已忽略。'); task_result = []; return;
    end
    
    task_result.missile_idx = 1;
    task_result.drones = drone;
    
    drone_res.theta = D1_override.theta;
    drone_res.v = D1_override.v;
    
    td = D1_override.td(:)';
    tf = D1_override.fuse(:)';
    [td(1),td(2),td(3)] = utils.enforce_sorted_times(td(1),td(2),td(3), params.T_DROP_MAX, params.T_DROP_GAP_MIN);
    tf = min(drone.T_FUSE_MAX, max(0.05, tf));
    
    drone_res.td = td;
    drone_res.tf = tf;
    
    task_result.x_drone = {drone_res};
    fprintf('已处理 FY1 固定策略。\n');
end