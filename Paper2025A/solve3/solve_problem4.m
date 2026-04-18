function result = solve_problem4()

params = utils.define_constants();
drones = [params.Drones(1), params.Drones(2), params.Drones(3)];
missile_idx = 1;

% 优化参数
OPT_RESTARTS = 8;
OPT_GENS = 420;
OPT_POP = 180;
USE_PARFOR_RESTART = true;
USE_PARFOR_INNER = true;

BOUNDS = zeros(12, 2);
for i = 1:3
    idx = 4*(i-1);
    BOUNDS(idx+1, :) = [-pi, +pi];
    BOUNDS(idx+2, :) = [params.V_DRONE_MIN, params.V_DRONE_MAX];
    BOUNDS(idx+3, :) = [0, 65];
    BOUNDS(idx+4, :) = [0.05, drones(i).T_FUSE_MAX];
end

obj_fun = @(x) objective_12D(x, drones, missile_idx, params);

%% 多重重启并行优化
if (USE_PARFOR_RESTART || USE_PARFOR_INNER || params.USE_PARFOR_POINTS) && isempty(gcp('nocreate'))
    parpool('threads');
end

resultsX = cell(OPT_RESTARTS, 1);
resultsF = zeros(OPT_RESTARTS, 1);

if USE_PARFOR_RESTART
    parfor r = 1:OPT_RESTARTS
        [xr, fr] = run_one_restart_12D(r, BOUNDS, drones, missile_idx, params, OPT_POP, OPT_GENS, USE_PARFOR_INNER);
        resultsX{r} = xr; resultsF(r) = fr;
    end
else
    for r = 1:OPT_RESTARTS
        [xr, fr] = run_one_restart_12D(r, BOUNDS, drones, missile_idx, params, OPT_POP, OPT_GENS, USE_PARFOR_INNER);
        resultsX{r} = xr; resultsF(r) = fr;
    end
end

[bestF, idx] = max(resultsF);
best_x = resultsX{idx};
fprintf('问题4最优总遮蔽时长 : %.4f s\n', bestF);

%% 导出结果
export_problem4_format('result2.xlsx', best_x, drones, missile_idx, params);

result.best_x = best_x;
result.max_duration = bestF;
end


%% 辅助函数

%% 目标函数 (12维)
function val = objective_12D(x, drones, missile_idx, params)
    [th1,v1,td1,f1, th2,v2,td2,f2, th3,v3,td3,f3] = unpack12(x);
    
    iv1 = utils.get_single_smoke_intervals(drones(1), th1, v1, td1, f1, missile_idx, params, params.DT_EVAL);
    iv2 = utils.get_single_smoke_intervals(drones(2), th2, v2, td2, f2, missile_idx, params, params.DT_EVAL);
    iv3 = utils.get_single_smoke_intervals(drones(3), th3, v3, td3, f3, missile_idx, params, params.DT_EVAL);
    
    union_iv = utils.merge_intervals({iv1, iv2, iv3});
    val = sum(union_iv(:, 2) - union_iv(:, 1));
end

%% 单次重启优化主流程
function [x_best, f_best] = run_one_restart_12D(seed, BOUNDS, drones, missile_idx, params, POP, GENS, use_parfor)
    fprintf('  开始第 %d 次重启优化 (问题4)...\n', seed);
    rng(1000 + seed);
    obj_fun = @(x) objective_12D(x, drones, missile_idx, params);

    C1 = seed_list_single_robust(drones(1), missile_idx, params);
    C2 = seed_list_single_robust(drones(2), missile_idx, params);
    C3 = seed_list_single_robust(drones(3), missile_idx, params);
    
    seed_pack = [];
    if ~isempty(C1) && ~isempty(C2) && ~isempty(C3)
        S1 = C1(1:min(6,size(C1,1)), 1:4);
        S2 = C2(1:min(6,size(C2,1)), 1:4);
        S3 = C3(1:min(6,size(C3,1)), 1:4);
        for i=1:size(S1,1), for j=1:size(S2,1), for k=1:size(S3,1)
            seed_pack(end+1,:) = [S1(i,:), S2(j,:), S3(k,:)];
            if size(seed_pack,1) >= 24, break; end
        end, if size(seed_pack,1) >= 24, break; end, end, if size(seed_pack,1) >= 24, break; end, end
    end
    
    [pop, fit, muF, muCR, archive] = utils.jade_init(BOUNDS, POP, obj_fun, use_parfor);
    
    if ~isempty(seed_pack)
        nInject = min(size(seed_pack,1), min(20, POP));
        for ii=1:nInject
            pop(ii,:) = utils.clamp_bounds(seed_pack(ii,:), BOUNDS);
            fit(ii)   = obj_fun(pop(ii,:));
        end
    end

    for g = 1:GENS
        pop = wrap_bounds_12D(pop, drones);
        [pop, fit, muF, muCR, archive] = utils.jade_ask(pop, fit, muF, muCR, archive, BOUNDS, obj_fun, use_parfor);
        if mod(g, 50) == 0
            fprintf('    [重启 %d] 第 %d/%d 代, 当前最优: %.4f s\n', seed, g, GENS, max(fit));
        end
    end
    
    [~, idx] = max(fit);
    x_r = pop(idx, :);
    
    [x_best, f_best] = local_refine_12D(x_r, drones, missile_idx, params, obj_fun);
    fprintf('  第 %d 次重启完成, 最优值: %.4f s\n', seed, f_best);
end

%% 局部精炼
function [x_best, f_best] = local_refine_12D(x0, drones, missile_idx, params, obj_fun)
    x_best = wrap_bounds_12D(x0, drones);
    f_best = obj_fun(x_best);
    T = 0.25;
    sigma = repmat([0.01, 0.8, 0.4, 0.15], 1, 3);
    
    for it = 1:560
        cand = x_best + sigma .* randn(1,12);
        cand = wrap_bounds_12D(cand, drones);
        f_cand = obj_fun(cand);
        if (f_cand > f_best) || (rand < exp((f_cand - f_best)/max(1e-9, T)))
            x_best = cand; f_best = f_cand;
        end
        T = T * 0.996; sigma = sigma * 0.997;
    end
    
    x_best = phase_polish_12D(x_best, drones, missile_idx, params, obj_fun);
    f_best = obj_fun(x_best);
end

function x_out = phase_polish_12D(x_in, drones, missile_idx, params, obj_fun)
    x = x_in; fx = obj_fun(x);
    td_steps = -1.5:0.25:1.5;
    fu_steps = -0.8:0.10:0.8;
    for i=1:3
        b = 4*(i-1); td_idx = b+3; f_idx = b+4;
        base_td = x(td_idx); base_fu = x(f_idx);
        best_local = fx; best_pair = [base_td, base_fu];
        for dtd = td_steps
            td_try = base_td + dtd;
            if td_try < 0 || td_try > 65, continue; end
            for dfu = fu_steps
                fu_try = min(max(base_fu + dfu, 0.05), drones(i).T_FUSE_MAX);
                y = x; y(td_idx) = td_try; y(f_idx) = fu_try;
                fy = obj_fun(y);
                if fy > best_local, best_local = fy; best_pair = [td_try, fu_try]; end
            end
        end
        x(td_idx) = best_pair(1); x(f_idx) = best_pair(2); fx = best_local;
    end
    x_out = x;
end

function cand_list = seed_list_single_robust(drone, missile_idx, params)
    t_grid  = linspace(5.5, 70.0, 120);
    fuse_list = unique([linspace(0.3,4,8), linspace(4,10,6), linspace(10,18,5)]);
    rows = [];
    for t_act = t_grid
        L = utils.get_missile_pos(missile_idx, t_act, params);
        for t_fuse = fuse_list
            if t_fuse > drone.T_FUSE_MAX, continue; end
            z_act = drone.Z0 - 0.5*params.g*(t_fuse^2);
            if z_act <= 0, continue; end
            
            Qxy = intersections_xy_all(L, z_act, missile_idx, params);
            if isempty(Qxy), continue; end
            Pxy = mean(Qxy, 1); % 鲁棒中心点

            delta = Pxy - drone.XY0; v_req = norm(delta) / t_act;
            if v_req < params.V_DRONE_MIN || v_req > params.V_DRONE_MAX, continue; end
            
            theta = atan2(delta(2), delta(1)); t_drop = t_act - t_fuse;
            iv = utils.get_single_smoke_intervals(drone, theta, v_req, t_drop, t_fuse, missile_idx, params, params.DT_EVAL);
            dur = sum(iv(:,2)-iv(:,1));
            if dur > 0, rows(end+1,:) = [theta, v_req, t_drop, t_fuse, dur]; end %#ok<AGROW>
        end
    end
    if isempty(rows), cand_list = []; return; end
    rows = sortrows(rows, -5); % 按时长降序
    cand_list = rows(1:min(64, size(rows,1)), :);
end

function Qxy = intersections_xy_all(L, z_act, missile_idx, params)
    K = size(params.Target.FacePoints, 1);
    acc = zeros(K, 2); m = 0;
    for k = 1:K
        S = params.Target.FacePoints(k,:);
        dz = S(3) - L(3);
        if abs(dz) < 1e-9, continue; end
        s = (z_act - L(3)) / dz;
        if s < 0 || s > 1, continue; end
        Q = L + s*(S - L);
        m = m + 1; acc(m,:) = Q(1:2);
    end
    if m == 0, Qxy = []; else, Qxy = acc(1:m,:); end
end

function [th1,v1,td1,f1, th2,v2,td2,f2, th3,v3,td3,f3] = unpack12(x)
    th1=x(1); v1=x(2); td1=x(3); f1=x(4); th2=x(5); v2=x(6); td2=x(7); f2=x(8); th3=x(9); v3=x(10); td3=x(11); f3=x(12);
end

function pop = wrap_bounds_12D(pop, drones)
    for i = 1:size(pop, 1)
        x = pop(i, :);
        for d = 1:3
            b = 4*(d-1);
            x(b+1) = mod(x(b+1) + pi, 2*pi) - pi; % 角度 wrap
            x(b+4) = min(drones(d).T_FUSE_MAX, max(0.05, x(b+4))); % 引信 clamp
        end
        pop(i, :) = x;
    end
end

function export_problem4_format(filename, x_solution, drones, missile_idx, params)
    [th1,v1,td1,f1, th2,v2,td2,f2, th3,v3,td3,f3] = unpack12(x_solution);
    X = [th1,v1,td1,f1; th2,v2,td2,f2; th3,v3,td3,f3];

    headers = { ...
        '无人机编号', '无人机运动方向', ['无人机运动速度' char(10) '(m/s)'], ...
        ['烟幕干扰弹投放点的x坐标' char(10) '(m)'], ['烟幕干扰弹投放点的y坐标' char(10) '(m)'], ['烟幕干扰弹投放点的z坐标' char(10) '(m)'], ...
        ['烟幕干扰弹起爆点的x坐标' char(10) '(m)'], ['烟幕干扰弹起爆点的y坐标' char(10) '(m)'], ['烟幕干扰弹起爆点的z坐标' char(10) '(m)'], ...
        ['有效干扰时长' char(10) '(s)']};
    all_data = cell(3, numel(headers));

    for i = 1:3
        drone = drones(i);
        theta = X(i,1); v = X(i,2); t_drop = X(i,3); t_fuse = X(i,4);
        
        u = [cos(theta), sin(theta)];
        t_act = t_drop + t_fuse;
        z_act = max(0, drone.Z0 - 0.5 * params.g * t_fuse^2);
        
        P_drop = [drone.XY0 + v * t_drop * u, drone.Z0];
        P_act = [drone.XY0 + v * t_act * u, z_act];
        
        iv = utils.get_single_smoke_intervals(drone, theta, v, t_drop, t_fuse, missile_idx, params, params.DT_EXPORT);
        duration = sum(iv(:, 2) - iv(:, 1));
        
        theta_deg_360 = mod(rad2deg(theta), 360);
        
        all_data(i, :) = {drone.name, theta_deg_360, v, ...
                          P_drop(1), P_drop(2), P_drop(3), ...
                          P_act(1), P_act(2), P_act(3), ...
                          duration};
    end
    
    writecell([headers; all_data], filename, 'Sheet', 'Sheet1');
    
    note_text = {'注：以x轴为正向，逆时针方向为正，取值0~360(度)。'};
    writecell(note_text, filename, 'Sheet', 'Sheet1', 'Range', 'A6');
    
    fprintf('结果已根据图片格式保存到 %s\n', filename);
end