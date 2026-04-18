function params = solve_q4_optimization()
    % Q4 优化部分：求解最短的S形调头路径
    
    % --- 1. 定义常量 ---
    p = 1.7;            % 螺距 (m)
    b = p / (2*pi);     % 螺线常数
    R_turn = 4.5;       % 调头区域半径 (m)
    
    % --- 2. 盘入螺线 S_in 的几何函数 ---
    pos_in = @(th) [b*th.*cos(th); b*th.*sin(th)];
    tan_in = @(th) [cos(th)-th.*sin(th); sin(th)+th.*cos(th)];
    
    % --- 3. 盘出螺线 S_out 的几何函数 (中心对称) ---
    pos_out = @(th) -pos_in(th - pi); % r_out(th) = -r_in(th-pi)
    tan_out = @(th) -tan_in(th - pi);
    
    % --- 4. 计算固定的入口点 P_in ---
    theta_in = R_turn / b;
    P_in = pos_in(theta_in);
    T_in = tan_in(theta_in);
    t_in = T_in / norm(T_in);
    n_in = [t_in(2); -t_in(1)]; % 内法线 (指向凹侧)
    
    % --- 5. 定义约束和目标函数 ---
    
    % 约束函数: g(theta_out, R2) = ||C1-C2||^2 - (3*R2)^2 = 0
    function g_val = constraint_func(theta_out, R2)
        R1 = 2 * R2;
        C1 = P_in + R1 * n_in;
        
        P_out = pos_out(theta_out);
        T_out = tan_out(theta_out);
        t_out = T_out / norm(T_out);
        n_out = [-t_out(2); t_out(1)]; % 内法线 (S形，凹向相反)
        
        C2 = P_out + R2 * n_out;
        
        g_val = norm(C1 - C2)^2 - (3*R2)^2;
    end

    % 目标函数: L_turn(R2)
    function [L, details] = objective_func(R2)
        % a. 对于给定的 R2，求解 theta_out
        % 初始猜测：theta_out 约等于 theta_in + pi
        theta_out_guess = theta_in + pi;
        try
            theta_out = fzero(@(th) constraint_func(th, R2), theta_out_guess);
        catch
            L = inf; details = []; return;
        end
        
        % b. 计算几何参数
        R1 = 2 * R2;
        C1 = P_in + R1 * n_in;
        
        P_out = pos_out(theta_out);
        T_out = tan_out(theta_out);
        t_out = T_out / norm(T_out);
        n_out = [-t_out(2); t_out(1)];
        C2 = P_out + R2 * n_out;
        
        % c. 计算圆心角
        Pt = (C1 + 2*C2) / 3;
        v1_in = P_in - C1;
        v1_t  = Pt - C1;
        delta_alpha1 = acos(dot(v1_in, v1_t) / (norm(v1_in)*norm(v1_t)));
        
        v2_out = P_out - C2;
        v2_t   = Pt - C2;
        delta_alpha2 = acos(dot(v2_out, v2_t) / (norm(v2_out)*norm(v2_t)));
        
        % d. 计算总长
        L_arc1 = R1 * delta_alpha1;
        L_arc2 = R2 * delta_alpha2;
        L = L_arc1 + L_arc2;
        
        if nargout > 1
            details = struct('R1', R1, 'R2', R2, 'C1', C1, 'C2', C2, ...
                'P_in', P_in, 'P_out', P_out, 'Pt', Pt, ...
                'theta_in', theta_in, 'theta_out', theta_out, ...
                'L_arc1', L_arc1, 'L_arc2', L_arc2, 'L_total', L);
        end
    end

    % --- 6. 执行优化 ---
    fprintf('开始优化调头路径...\n');
    R2_lower_bound = 0.5;
    R2_upper_bound = 2.5;
    options = optimset('TolX', 1e-9);
    [R2_opt, L_opt] = fminbnd(@objective_func, R2_lower_bound, R2_upper_bound, options);
    
    % --- 7. 获取最优参数并返回 ---
    [~, params] = objective_func(R2_opt);
    
    fprintf('优化完成。\n');
    fprintf('最短调头路径长度: %.4f m\n', L_opt);
    fprintf('最优参数: R1=%.4f m, R2=%.4f m, theta_out=%.4f rad\n', ...
        params.R1, params.R2, params.theta_out);
    
    % 添加基础物理参数
    params.p = p;
    params.b = b;
    params.v = 1.0; % m/s
end