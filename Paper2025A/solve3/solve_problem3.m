function result = solve_problem3()
params = utils.define_constants();
drone = params.Drones(1); % FY1

%% 优化参数
OPT_RESTARTS = 4;
OPT_GENS = 300;
OPT_POP = 240;
USE_PARFOR_RESTART = true;
USE_PARFOR_INNER = true;

BOUNDS = [ -pi, pi;                          
           params.V_DRONE_MIN, params.V_DRONE_MAX;
           0, 65;
           params.T_DROP_GAP_MIN, 80;
           params.T_DROP_GAP_MIN, 80;
           0.05, drone.T_FUSE_MAX;
           0.05, drone.T_FUSE_MAX;
           0.05, drone.T_FUSE_MAX ];

obj_fun = @(x) objective_8D(x, drone, params);

%% 多重重启并行优化
if USE_PARFOR_RESTART && isempty(gcp('nocreate')), parpool('threads'); end

resultsX = cell(OPT_RESTARTS, 1);
resultsF = zeros(OPT_RESTARTS, 1);

if USE_PARFOR_RESTART
    parfor r = 1:OPT_RESTARTS
        [xr, fr] = run_one_restart(r, BOUNDS, obj_fun, OPT_POP, OPT_GENS, USE_PARFOR_INNER);
        resultsX{r} = xr; resultsF(r) = fr;
    end
else
    for r = 1:OPT_RESTARTS
        [xr, fr] = run_one_restart(r, BOUNDS, obj_fun, OPT_POP, OPT_GENS, USE_PARFOR_INNER);
        resultsX{r} = xr; resultsF(r) = fr;
    end
end

[bestF, idx] = max(resultsF);
best_x = resultsX{idx};
fprintf('[最终结果] 问题3最优总遮蔽时长 ≈ %.4f s\n', bestF);

%% 导出结果
utils.export_problem3_format('result1.xlsx', best_x, drone, params);

result.best_x = best_x;
result.max_duration = bestF;
end

%% 辅助函数
function val = objective_8D(x, drone, params)
    theta = x(1); v = x(2); t1 = x(3); d12 = x(4); d23 = x(5);
    f1 = x(6); f2 = x(7); f3 = x(8);
    
    t2 = t1 + d12;
    t3 = t2 + d23;
    
    iv1 = utils.get_single_smoke_intervals(drone, theta, v, t1, f1, 1, params, params.DT_EVAL);
    iv2 = utils.get_single_smoke_intervals(drone, theta, v, t2, f2, 1, params, params.DT_EVAL);
    iv3 = utils.get_single_smoke_intervals(drone, theta, v, t3, f3, 1, params, params.DT_EVAL);
    
    union_iv = utils.merge_intervals({iv1, iv2, iv3});
    val = sum(union_iv(:, 2) - union_iv(:, 1));
end

function [x_best, f_best] = run_one_restart(seed, BOUNDS, obj_fun, POP, GENS, use_parfor)
    fprintf('  开始第 %d 次重启优化...\n', seed);
    rng(seed);
    
    [pop, fit, muF, muCR, archive] = utils.jade_init(BOUNDS, POP, obj_fun, use_parfor);
    for g = 1:GENS
        pop = wrap_bounds_8D(pop, BOUNDS);
        [pop, fit, muF, muCR, archive] = utils.jade_ask(pop, fit, muF, muCR, archive, BOUNDS, obj_fun, use_parfor);
        if mod(g, 50) == 0
            fprintf('    [重启 %d] 第 %d/%d 代, 当前最优: %.4f s\n', seed, g, GENS, max(fit));
        end
    end
    
    [f_best, idx] = max(fit);
    x_best = pop(idx, :);
    fprintf('  第 %d 次重启完成, 最优值: %.4f s\n', seed, f_best);
end

function pop = wrap_bounds_8D(pop, BOUNDS)
    pop(:, 1) = mod(pop(:, 1) + pi, 2*pi) - pi;
    for i = 1:size(pop, 1)
        pop(i, :) = utils.clamp_bounds(pop(i, :), BOUNDS);
    end
end