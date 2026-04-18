function result = solve_drone_assignment()

%% 初始化模型参数
g      = 9.8;            % 重力加速度
v_missile = 300.0;       % 导弹飞行速度
v_drone_max = 140.0;     % 无人机最大飞行速度
T_max_window = 120.0;    % 用于计算可达性的最长模拟时间
dt     = 0.1;            % 仿真时间步长
eps_w  = 1e-6;           % 一个小常数，防止除以零

% 定义真目标
TrueTarget.R   = 7.0;                 % 底面半径 (m)
TrueTarget.zmin= 0.0;                 % 底面高度 (m)
TrueTarget.zmax= 10.0;                % 顶面高度 (m)
TrueTarget.xyC = [0.0, 200.0];        % 底面圆心坐标 (x,y)

% 导弹初始状态
Missile0 = [ 20000.0,     0.0, 2000.0;   % M1
             19000.0,   600.0, 2100.0;   % M2
             18000.0,  -600.0, 1900.0];  % M3
U_Missile = -Missile0 ./ vecnorm(Missile0, 2, 2);

% 无人机初始状态
Drones = struct([]);
Drones(1).name='FY1'; Drones(1).xy0=[17800,     0]; Drones(1).z0=1800;
Drones(2).name='FY2'; Drones(2).xy0=[12000,  1400]; Drones(2).z0=1400;
Drones(3).name='FY3'; Drones(3).xy0=[ 6000, -3000]; Drones(3).z0= 700;
Drones(4).name='FY4'; Drones(4).xy0=[11000,  2000]; Drones(4).z0=1800;
Drones(5).name='FY5'; Drones(5).xy0=[13000, -2000]; Drones(5).z0=1300;

n_drones = numel(Drones);
n_missiles = size(Missile0, 1);

%% 计算分配权重矩阵

W = zeros(n_drones, n_missiles); 
t_star = inf(n_drones, n_missiles); 
ts = 0:dt:T_max_window; 

for m_idx = 1:n_missiles
    missile_traj = Missile0(m_idx,:) + v_missile * ts(:) .* U_Missile(m_idx,:);
    
    for d_idx = 1:n_drones
        drone_xy0 = Drones(d_idx).xy0;
        
        for k = 1:numel(ts)
            t_current = ts(k);
            missile_pos_k = missile_traj(k, :);
            missile_pos_xy_k = missile_pos_k(1:2);
            
            target_point_k = find_closest_point_on_target(missile_pos_k, TrueTarget);
            target_point_xy_k = target_point_k(1:2);

            dist_to_LoS = point_to_segment_dist2d(drone_xy0, missile_pos_xy_k, target_point_xy_k);

            if dist_to_LoS <= v_drone_max * t_current
                t_star(d_idx, m_idx) = t_current; 
                break; 
            end
        end
        
        if isfinite(t_star(d_idx, m_idx))
            W(d_idx, m_idx) = 1 / (t_star(d_idx, m_idx) + eps_w);
        else
            W(d_idx, m_idx) = 0.0;
        end
    end
end

%% 构建并求解模型
c = -W(:);
intcon = 1:numel(c);

A = []; b = [];
Aeq = []; beq = [];

% 每架无人机最多被分配给一个导弹
A_drones = zeros(n_drones, n_drones * n_missiles);
for j = 1:n_drones
    for m = 1:n_missiles
        idx = j + (m-1) * n_drones;
        A_drones(j, idx) = 1;
    end
end
b_drones = ones(n_drones, 1);
A = [A; A_drones];
b = [b; b_drones];

% 每枚导弹至少被一架无人机负责
A_missiles = zeros(n_missiles, n_drones * n_missiles);
for m = 1:n_missiles
    for j = 1:n_drones
        idx = j + (m-1) * n_drones;
        A_missiles(m, idx) = -1;
    end
end
b_missiles = -ones(n_missiles, 1);
A = [A; A_missiles];
b = [b; b_missiles];

x11_idx = 1 + (1-1)*n_drones;
x12_idx = 1 + (2-1)*n_drones;
x13_idx = 1 + (3-1)*n_drones;
Aeq_hard = zeros(3, n_drones*n_missiles); 
beq_hard = zeros(3,1);
Aeq_hard(1, x11_idx) = 1; beq_hard(1) = 1;
Aeq_hard(2, x12_idx) = 1; beq_hard(2) = 0;
Aeq_hard(3, x13_idx) = 1; beq_hard(3) = 0;
Aeq = [Aeq; Aeq_hard];
beq = [beq; beq_hard];


lb = zeros(n_drones * n_missiles, 1);
ub = ones(n_drones * n_missiles, 1);

% 求解
x_opt = [];
useMILP = license('test','Optimization_Toolbox');
if useMILP
    opts = optimoptions('intlinprog','Display','off');
    try
        [x_opt, ~, exitflag] = intlinprog(c, intcon, A, b, Aeq, beq, lb, ub, opts);
        if exitflag <= 0
            x_opt = [];
            warning('MILP 求解器未能找到最优解。');
        end
    catch ME
        x_opt = [];
        warning('%s: %s', ME.identifier, ME.message);
    end
end

if isempty(x_opt)
    warning('intlinprog 不可用或求解失败。任务分配未完成。');
    result = [];
    return;
end

%% 输出结果
X_solution = reshape(round(x_opt), [n_drones, n_missiles]);

assignment.M1 = find(X_solution(:,1) == 1).';
assignment.M2 = find(X_solution(:,2) == 1).';
assignment.M3 = find(X_solution(:,3) == 1).';

fprintf('最佳任务分配方案:\n');
fprintf('  导弹 M1 <- 由无人机 {%s} 负责\n', strjoin({Drones(assignment.M1).name}, ', '));
fprintf('  导弹 M2 <- 由无人机 {%s} 负责\n', strjoin({Drones(assignment.M2).name}, ', '));
fprintf('  导弹 M3 <- 由无人机 {%s} 负责\n', strjoin({Drones(assignment.M3).name}, ', '));

result.AssignmentMatrix = X_solution;
result.WeightMatrix = W;
result.TimeToInterceptMatrix = t_star;
result.Assignment = assignment;
result.Drones = Drones;
result.Missiles = Missile0;

end


%% 辅助函数

function S = find_closest_point_on_target(P, Target)

x = P(1); y = P(2); z = P(3);
xc = Target.xyC(1); yc = Target.xyC(2);
R = Target.R;
z_min = Target.zmin;
z_max = Target.zmax;

wx = x - xc;
wy = y - yc;
r_xy = hypot(wx, wy);

if r_xy < 1e-12 
    lat_x = xc + R;
    lat_y = yc;
else
    lat_x = xc + R * (wx / r_xy);
    lat_y = yc + R * (wy / r_xy);
end
lat_z = min(z_max, max(z_min, z));
P_lateral = [lat_x, lat_y, lat_z];

if r_xy <= R
    cap_x = x;
    cap_y = y;
else
    cap_x = xc + R * (wx / r_xy);
    cap_y = yc + R * (wy / r_xy);
end
P_top = [cap_x, cap_y, z_max];
P_bottom = [cap_x, cap_y, z_min];

dist_lat = norm(P - P_lateral);
dist_top = norm(P - P_top);
dist_bot = norm(P - P_bottom);

[~, min_idx] = min([dist_lat, dist_top, dist_bot]);
switch min_idx
    case 1
        S = P_lateral;
    case 2
        S = P_top;
    otherwise
        S = P_bottom;
end
end

function d = point_to_segment_dist2d(P, A, B)
AP = P - A;
AB = B - A;
len_sq_AB = dot(AB, AB);

if len_sq_AB < eps
    d = norm(P - A);
    return;
end

t = dot(AP, AB) / len_sq_AB;
t = max(0, min(1, t));

closest_point = A + t * AB;
d = norm(P - closest_point);
end