%% Main script to simulate the "Bench Dragon" movement and calculate kinematics
% This script is a MATLAB translation of the provided Python code.
% CORRECTED VERSION

clear; clc;

%% --- Physical Constants and Parameters ---
p = 0.55;                 % Screw pitch (m), equivalent to Python 'd'
b = p / (2*pi);           % Archimedean spiral constant r = b*theta
v0 = 1.0;                 % Tangential velocity of the dragon's head (m/s)
theta_initial = 32*pi;    % Initial angle of the head

num_times = 301;          % Total number of time steps (0 to 300)
num_nodes = 223;          % Total number of nodes (bench connection points)
t_list = 0:(num_times-1); % Time vector from 0 to 300 seconds

% Define the length of each segment
lengths = [2.86, repelem(1.65, 1, num_nodes - 2)];

%% --- Initialize Data Storage ---
pos_data = zeros(2 * num_nodes, num_times);
spd_data = zeros(num_nodes, num_times);
theta_data = zeros(num_nodes, num_times);

%% --- Main Loop: Iterate through each time step ---
fprintf('Starting simulation...\n');
for k = 1:num_times
    t = t_list(k);
    fprintf('Calculating for time t = %d s...\n', t);

    % 1. ========= Calculate Position and Angle for All Nodes =========
    
    % --- Get head position (theta1) by solving the integral equation ---
    % Define the equation: S(initial) - S(theta) - v0*t = 0
    integral_eq = @(theta) arc_length(theta_initial, b) - arc_length(theta, b) - v0 * t;
    
    % Use fsolve, similar to scipy.fsolve
    % The initial guess is generated via linear interpolation, matching Python's logic
    theta_range = linspace(0, theta_initial, 10000);
    S_range = arc_length(theta_initial, b) - arrayfun(@(th) arc_length(th, b), theta_range);
    
    % ===================================================================
    % ======================= THIS IS THE FIX ===========================
    % ===================================================================
    initial_guess = interp1(S_range, theta_range, v0*t, 'linear', 'extrap');
    
    options = optimoptions('fsolve', 'Display', 'none'); % Suppress fsolve output
    theta1 = fsolve(integral_eq, initial_guess, options);
    r1 = b * theta1;
    
    % Store head data
    [x, y] = format_coord(r1, theta1);
    pos_data(1, k) = x;
    pos_data(2, k) = y;
    theta_data(1, k) = theta1;

    % --- Calculate positions for the rest of the nodes ---
    theta_front = theta1;
    r_front = r1;

    for i = 2:num_nodes
        l = lengths(i-1); % Get the length of the current segment
        [theta_back, r_back] = get_next_node(theta_front, r_front, l, b);
        
        % Store node data
        [x, y] = format_coord(r_back, theta_back);
        pos_data(2*i - 1, k) = x;
        pos_data(2*i, k) = y;
        theta_data(i, k) = theta_back;
        
        % Update for the next iteration
        theta_front = theta_back;
        r_front = r_back;
    end
    
    % 2. ========= Calculate Velocity for All Nodes =========
    dtheta_t = zeros(num_nodes, 1); % Column vector for current time step angular velocities

    % --- Head angular velocity ---
    theta1_t = theta_data(1, k);
    dtheta_t(1) = -v0 / (b * sqrt(1 + theta1_t^2));

    % --- Propagate angular velocity down the chain ---
    for i = 1:(num_nodes - 1)
        th_i = theta_data(i, k);
        th_i_plus_1 = theta_data(i + 1, k);
        
        [A, B] = partials(th_i, th_i_plus_1, b);
        
        if abs(B) < 1e-12 % Avoid division by zero
            dtheta_t(i + 1) = dtheta_t(i); % Assume same velocity in singular case
        else
            dtheta_t(i + 1) = -(A / B) * dtheta_t(i);
        end
    end
    
    % --- Calculate linear speed for each node ---
    for i = 1:num_nodes
        [vx, vy] = v_from_theta(theta_data(i, k), dtheta_t(i), b);
        spd_data(i, k) = hypot(vx, vy); % Equivalent to np.hypot
    end
end

fprintf('\nCalculation finished. Exporting data to CSV files...\n');

%% --- Data Export ---
% Create tables and write to CSV, similar to Pandas DataFrame.to_csv

% --- Position Data ---
pos_rows = cell(2 * num_nodes, 1);
for i = 1:num_nodes
    pos_rows{2*i - 1} = sprintf('node_%d_x', i);
    pos_rows{2*i} = sprintf('node_%d_y', i);
end
T_pos = array2table(pos_data, 'RowNames', pos_rows);
T_pos.Properties.VariableNames = "time_" + t_list;
writetable(T_pos, 'position_data_matlab.csv', 'WriteRowNames', true);
fprintf('Position data saved to position_data_matlab.csv\n');

% --- Speed Data ---
spd_rows = cell(num_nodes, 1);
for i = 1:num_nodes
    spd_rows{i} = sprintf('node_%d_speed', i);
end
T_spd = array2table(spd_data, 'RowNames', spd_rows);
T_spd.Properties.VariableNames = "time_" + t_list;
writetable(T_spd, 'speed_data_matlab.csv', 'WriteRowNames', true);
fprintf('Speed data saved to speed_data_matlab.csv\n');


%% ===================================================================
% ======================== LOCAL FUNCTIONS ==========================
% ===================================================================

function S = arc_length(theta, b)
    % Calculates arc length of r=b*theta from origin to theta.
    S = (b / 2.0) * (theta .* sqrt(1 + theta.^2) + asinh(theta));
end

function [x, y] = format_coord(r, theta)
    % Converts polar to Cartesian coordinates with small value formatting.
    x = r * cos(theta);
    y = r * sin(theta);
    if x > 0 && x < 1e-10, x = 0; end
    if y > 0 && y < 1e-10, y = 0; end
end

function [theta_next, r_next] = get_next_node(theta1, r1, l, b)
    % Solves for the position of the next node using the bisection method.
    
    % Constraint equation: r1^2 + r2^2 - 2*r1*r2*cos(theta2-theta1) - l^2 = 0
    % where r2 = b * theta2
    fun = @(theta2) r1^2 + (b*theta2)^2 - 2*r1*(b*theta2).*cos(theta2-theta1) - l^2;
    
    % Determine the search interval [a, b] for the root
    val = 1 - (l^2) / (2 * r1^2);
    val = max(-1.0, min(1.0, val)); % Clip value to [-1, 1] for acos
    alpha = acos(val);
    
    a = theta1 + 1e-12; % Lower bound (add epsilon to avoid zero-length interval)
    b_upper = theta1 + alpha;    % Upper bound
    
    % Call the bisection solver
    theta_next = bisection(fun, a, b_upper);
    r_next = b * theta_next;
end

function root = bisection(f, a, b, tol, max_iter)
    % Custom bisection method implementation matching the Python logic.
    if nargin < 4, tol = 1e-10; end
    if nargin < 5, max_iter = 1000; end
    
    fa = f(a);
    fb = f(b);

    if fa * fb >= 0
        % Logic from Python: if signs are not opposite, slightly expand range
        b_new = b + 0.1 * (b - a);
        if f(a) * f(b_new) < 0
            b = b_new;
        else
            % If it still fails, return midpoint as a fallback
            warning('Bisection method called with f(a) and f(b) of the same sign. Check function behavior.');
            root = (a+b)/2;
            return;
        end
    end
    
    for i = 1:max_iter
        c = (a + b) / 2;
        fc = f(c);
        if abs(fc) < tol || (b-a)/2 < tol
            root = c;
            return;
        end
        if fa * fc < 0
            b = c;
        else
            a = c;
            fa = fc; % Update fa to avoid re-evaluation
        end
    end
    root = (a+b)/2;
end

function [dFdth, dFdphi] = partials(th, ph, b_param)
    % Calculates partial derivatives of the constraint equation for velocity.
    dlt = th - ph;
    dFdth  = 2*b_param^2 * (th - ph*cos(dlt) + th*ph*sin(dlt));
    dFdphi = 2*b_param^2 * (ph - th*cos(dlt) - th*ph*sin(dlt));
end

function [vx, vy] = v_from_theta(theta, dtheta, b_param)
    % Calculates Cartesian velocity components from polar kinematics.
    vx = b_param * dtheta * (cos(theta) - theta * sin(theta));
    vy = b_param * dtheta * (sin(theta) + theta * cos(theta));
end