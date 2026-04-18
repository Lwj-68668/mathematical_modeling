function solve_question4_robust()
    % =========================================================================
    % ==  问题4：S形调头路径优化与动态模拟 (稳健修正版)
    % =========================================================================
    %
    % 修正说明:
    %   此版本解决了前一版中优化器返回非物理路径的问题。
    %   核心修正: 在优化函数 `objective_func` 内部，将不稳定的 `fzero`
    %   替换为更稳健的 `fminbnd` 来寻找最佳的 `theta_out`，确保找到
    %   的是几何上最合理的解，而不是一个错误的数学根。
    %
    % =========================================================================

    clc; close all;
    
    %% --- 1. 优化部分：求解最短调头路径 ---
    params = solve_optimization_robust();
    
    %% --- 2. 模拟部分：计算舞龙队随时间变化的位置和速度 ---
    [results, time_vec] = run_simulation(params);
    
    %% --- 3. 输出部分：生成Excel文件和摘要表 ---
    write_results_to_excel(results, time_vec, 'result4.xlsx', params);
    print_summary_table(results, time_vec);

end

% =========================================================================
% ==  本地函数区 (Local Functions)
% =========================================================================

%% ==================== 优化模块 (稳健版) ====================
function params = solve_optimization_robust()
    fprintf('### 1. 开始优化调头路径 (稳健模式)... ###\n');
    
    p = 1.7; b = p / (2*pi); R_turn = 4.5;
    
    pos_in = @(th) [b*th.*cos(th); b*th.*sin(th)];
    tan_in = @(th) [cos(th)-th.*sin(th); sin(th)+th.*cos(th)];
    pos_out = @(th) -pos_in(th - pi);
    tan_out = @(th) -tan_in(th - pi);
    
    theta_in = R_turn / b;
    P_in = pos_in(theta_in);
    T_in = tan_in(theta_in);
    t_in = T_in / norm(T_in);
    n_in = [-t_in(2); t_in(1)];
    
    function g_val = constraint_func(theta_out, R2)
        R1 = 2 * R2;
        C1 = P_in + R1 * n_in;
        P_out = pos_out(theta_out);
        T_out = tan_out(theta_out);
        t_out = T_out / norm(T_out);
        n_out = [-t_out(2); t_out(1)];
        C2 = P_out - R2 * n_out;
        g_val = norm(C1 - C2)^2 - (R1 + R2)^2;
    end

    function [L, details] = objective_func(R2)
        details = []; L = inf;
        if R2 <= 0, return; end
        
        % **核心修正**: 使用 fminbnd 寻找最小化约束误差的 theta_out
        error_func = @(th) abs(constraint_func(th, R2));
        search_range = [theta_in, theta_in + 2*pi]; % 在合理范围内搜索
        options = optimset('TolX', 1e-9, 'Display', 'off');
        [theta_out, min_error] = fminbnd(error_func, search_range(1), search_range(2), options);
        
        % 如果最小误差仍然很大，说明这个R2无解，返回无穷大长度
        if min_error > 1e-6
            return;
        end
        
        R1 = 2 * R2;
        C1 = P_in + R1 * n_in;
        P_out = pos_out(theta_out);
        T_out = tan_out(theta_out);
        t_out = T_out / norm(T_out);
        n_out = [-t_out(2); t_out(1)];
        C2 = P_out - R2 * n_out;
        
        Pt = (R2*C1 + R1*C2) / (R1 + R2);
        
        v1_in = P_in - C1; v1_t  = Pt - C1;
        delta_alpha1 = acos(dot(v1_in, v1_t) / (R1^2));
        
        v2_out = P_out - C2; v2_t   = Pt - C2;
        delta_alpha2 = acos(dot(v2_out, v2_t) / (R2^2));
        
        L = R1 * delta_alpha1 + R2 * delta_alpha2;
        
        if nargout > 1
            details = struct('R1', R1, 'R2', R2, 'C1', C1, 'C2', C2, ...
                'P_in', P_in, 'P_out', P_out, 'Pt', Pt, ...
                'theta_in', theta_in, 'theta_out', theta_out, ...
                'L_arc1', R1 * delta_alpha1, 'L_arc2', R2 * delta_alpha2, 'L_total', L);
        end
    end

    options = optimset('TolX', 1e-9);
    [R2_opt, L_opt] = fminbnd(@objective_func, 0.5, 3.0, options);
    
    [~, params] = objective_func(R2_opt);
    
    fprintf('优化完成。\n');
    fprintf('  -> 最短调头路径长度: %.6f m\n', L_opt);
    fprintf('  -> 最优参数: R1=%.4f m, R2=%.4f m, theta_out=%.4f rad\n\n', ...
        params.R1, params.R2, params.theta_out);
    
    params.p = p; params.b = b; params.v = 1.0;
end


%% ==================== 模拟模块 (与之前相同) ====================
function [results, time_vec] = run_simulation(params)
    fprintf('### 2. 开始动态模拟 (t = -100s to 100s)... ###\n');
    
    N_board = 223; N_handle = N_board + 1;
    d = zeros(N_board, 1);
    d(1) = 3.41 - 2*0.275; d(2:end) = 2.20 - 2*0.275;
    
    path_func = create_path_function(params);
    
    options = optimset('Display','off', 'TolX', 1e-12);
    solver_s_next = @(s_prev, dist) fzero(@(s_next) norm(path_func(s_next).pos - path_func(s_prev).pos)^2 - dist^2, s_prev - dist, options);
    
    prop_speed = @(s_prev, s_dot_prev, s_next) ...
        (dot(path_func(s_prev).pos - path_func(s_next).pos, path_func(s_prev).tan) / ...
         dot(path_func(s_prev).pos - path_func(s_next).pos, path_func(s_next).tan)) * s_dot_prev;

    time_vec = -100:1:100;
    results = zeros(N_handle, numel(time_vec), 5); % x, y, vx, vy, speed

    for t_idx = 1:numel(time_vec)
        t = time_vec(t_idx);
        if mod(t, 20) == 0, fprintf('  t = %d s\n', t); end
        
        s_arc = zeros(N_handle, 1); s_dot = zeros(N_handle, 1);
        s_arc(1) = params.v * t; s_dot(1) = params.v;
        
        head_geom = path_func(s_arc(1));
        results(1, t_idx, 1:2) = head_geom.pos;
        results(1, t_idx, 3:4) = s_dot(1) * head_geom.tan;
        
        for i = 2:N_handle
            try
                s_arc(i) = solver_s_next(s_arc(i-1), d(i-1));
                s_dot(i) = prop_speed(s_arc(i-1), s_dot(i-1), s_arc(i));
            catch
                % 如果求解失败 (路径太扭曲), 保持与前一个点重合以标记错误
                s_arc(i) = s_arc(i-1); s_dot(i) = s_dot(i-1);
            end
            
            geom = path_func(s_arc(i));
            results(i, t_idx, 1:2) = geom.pos;
            results(i, t_idx, 3:4) = s_dot(i) * geom.tan;
        end
        
        results(:, t_idx, 5) = vecnorm(squeeze(results(:, t_idx, 3:4))', 2)';
    end
    fprintf('模拟完成。\n\n');
end

function path_func = create_path_function(params)
    b = params.b; L1 = params.L_arc1; L_turn = params.L_total;
    P_in = params.P_in; C1 = params.C1; C2 = params.C2;
    theta_in = params.theta_in; theta_out = params.theta_out;
    
    U = @(th) 0.5 * b * (th .* sqrt(1+th.^2) + asinh(th));
    options = optimset('Display','off', 'TolX', 1e-12);
    U_inv = @(S) fzero(@(th) U(th) - S, S/b, options);
    
    U_out_start = U(theta_out - pi);
    U_out_inv = @(S) fzero(@(th) U(th-pi) - U_out_start - S, theta_out, options);

    function geom = getPathPoint(s)
        if s < 0
            theta = U_inv(U(theta_in) + s);
            pos = [b*theta*cos(theta); b*theta*sin(theta)];
            T = [cos(theta)-theta*sin(theta); sin(theta)+theta*cos(theta)];
            tan = T / norm(T);
        elseif s <= L1
            v_start = P_in - C1; angle = s / params.R1;
            R_mat = [cos(angle), -sin(angle); sin(angle), cos(angle)];
            pos = C1 + R_mat * v_start;
            tan_vec = R_mat * [-v_start(2); v_start(1)];
            tan = tan_vec / norm(tan_vec);
        elseif s <= L_turn
            s_rel = s - L1; v_start = params.Pt - C2; angle = s_rel / params.R2;
            R_mat = [cos(angle), -sin(angle); sin(angle), cos(angle)];
            pos = C2 + R_mat * v_start;
            tan_vec = R_mat * [-v_start(2); v_start(1)];
            tan = tan_vec / norm(tan_vec);
        else
            s_rel = s - L_turn; theta = U_out_inv(s_rel);
            pos = -[b*(theta-pi)*cos(theta-pi); b*(theta-pi)*sin(theta-pi)];
            T = -([cos(theta-pi)-(theta-pi)*sin(theta-pi); sin(theta-pi)+(theta-pi)*cos(theta-pi)]);
            tan = T / norm(T);
        end
        geom = struct('pos', pos, 'tan', tan);
    end
    path_func = @getPathPoint;
end


%% ==================== 输出模块 (与之前相同) ====================
function write_results_to_excel(results, time_vec, filename, params)
    fprintf('### 3. 正在将结果写入 %s... ###\n', filename);
    if exist(filename, 'file'), delete(filename); end
    
    time_headers = cell(1, numel(time_vec));
    for i = 1:numel(time_vec), time_headers{i} = sprintf('t = %d s', time_vec(i)); end
    
    pos_row_names = {'龙头 x (m)'; '龙头 y (m)'; '第1节龙身 x (m)'; '第1节龙身 y (m)'; ...
        '第51节龙身 x (m)'; '第51节龙身 y (m)'; '第101节龙身 x (m)'; '第101节龙身 y (m)'; ...
        '第151节龙身 x (m)'; '第151节龙身 y (m)'; '第201节龙身 x (m)'; '第201节龙身 y (m)'; ...
        '龙尾（后） x (m)'; '龙尾（后） y (m)'};
    
    spd_row_names = {'龙头 (m/s)'; '第1节龙身 (m/s)'; '第51节龙身 (m/s)'; ...
        '第101节龙身 (m/s)'; '第151节龙身 (m/s)'; '第201节龙身 (m/s)'; '龙尾（后） (m/s)'};
        
    handle_indices = [1, 2, 52, 102, 152, 202, 224];

    pos_data = cell(numel(pos_row_names), numel(time_vec));
    for i = 1:numel(handle_indices)
        idx = handle_indices(i);
        pos_data(2*i-1, :) = num2cell(round(squeeze(results(idx, :, 1)), 6));
        pos_data(2*i, :)   = num2cell(round(squeeze(results(idx, :, 2)), 6));
    end
    pos_table = [ [{'把手位置'}; pos_row_names], [time_headers; pos_data] ];
    writecell(pos_table, filename, 'Sheet', '位置', 'Range', 'A1');

    spd_data = cell(numel(spd_row_names), numel(time_vec));
    for i = 1:numel(handle_indices)
        idx = handle_indices(i);
        spd_data(i, :) = num2cell(round(squeeze(results(idx, :, 5)), 6));
    end
    spd_table = [ [{'把手速度'}; spd_row_names], [time_headers; spd_data] ];
    writecell(spd_table, filename, 'Sheet', '速度', 'Range', 'A1');
    
    param_info = {
        '参数名称', '值', '单位';
        '螺距 p', params.p, 'm';
        '龙头速度 v', params.v, 'm/s';
        '--- 最优路径 ---', '', '';
        '最短调头长度 L_turn', params.L_total, 'm';
        '大圆弧半径 R1', params.R1, 'm';
        '小圆弧半径 R2', params.R2, 'm';
        '入口点 P_in (x,y)', sprintf('%.4f, %.4f', params.P_in), 'm';
        '出口点 P_out (x,y)', sprintf('%.4f, %.4f', params.P_out), 'm';
    };
    writecell(param_info, filename, 'Sheet', '参数摘要', 'Range', 'A1');
    
    fprintf('结果已成功写入 %s\n\n', filename);
end

function print_summary_table(results, time_vec)
    fprintf('### 4. 论文所需摘要表 ###\n');
    
    summary_times = [-100, -50, 0, 50, 100];
    handle_indices = [1, 2, 52, 102, 152, 202, 224];
    handle_names = {'龙头前把手', '第1节龙身', '第51节龙身', '第101节龙身', ...
                    '第151节龙身', '第201节龙身', '龙尾（后）'};
    
    fprintf('%-8s | %-15s | %-12s | %-12s | %-15s\n', ...
        '时间 (s)', '把手名称', '位置 x (m)', '位置 y (m)', '速度大小 (m/s)');
    fprintf('%s\n', repmat('-', 1, 70));

    for t_val = summary_times
        t_idx = find(time_vec == t_val, 1);
        if isempty(t_idx), continue; end
        
        for i = 1:numel(handle_indices)
            h_idx = handle_indices(i);
            x = results(h_idx, t_idx, 1); y = results(h_idx, t_idx, 2); spd = results(h_idx, t_idx, 5);
            fprintf('%-8d | %-15s | %12.6f | %12.6f | %15.6f\n', t_val, handle_names{i}, x, y, spd);
        end
        if t_val ~= summary_times(end), fprintf('%s\n', repmat('-', 1, 70)); end
    end
end