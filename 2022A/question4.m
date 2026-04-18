% =========================================================================
%                    CUMCM 2024 - Problem A - Question 4 (Corrected)
% -------------------------------------------------------------------------
% Objective: Find optimal linear (c_g1) and rotational (c_g2) damping
%            coefficients to maximize the total average power output for
%            the 4-DOF system.
% Method:    Genetic Algorithm (GA) coupled with time-domain simulation
%            of the non-linear ODE system, using corrected parameters
%            from the problem statement.
% =========================================================================

function problem4_solution_corrected()
    clear; clc; close all;
    
    fprintf('--- Problem 4: Optimizing Damping Coefficients for Maximum Power (Corrected) ---\n');

    % 1. DEFINE PHYSICAL PARAMETERS
    % A struct is used to hold all system parameters for easy passing to functions.
    params = struct();

    % Base parameters from Annex 3
    params.rho = 1025;      % Water density (kg/m^3)
    params.g = 9.8;         % Gravity (m/s^2)
    params.m = 2433;        % Oscillator mass (kg)
    params.M = 4866;        % Buoy mass (kg)
    params.k = 80000;       % Linear spring stiffness (N/m)
    params.R_f = 1;         % Buoy radius (m)
    params.kt = 250000;     % Torsional spring stiffness (N-m/rad) - CORRECTED
    params.K_theta = 8890.7;% Hydrostatic pitch stiffness (N-m) - CORRECTED from table

    % Parameters from Annex 4 for Problem 4 (ω = 1.9806 s^-1)
    params.omega = 1.9806;  % Wave circular frequency (rad/s)
    params.Ma = 1091.099;   % Heave added mass (kg) - CORRECTED
    params.cw = 528.5018;   % Heave radiation damping (N-s/m) - CORRECTED
    params.Fe = 1760;       % Heave excitation force amplitude (N) - CORRECTED
    params.J_M = 7142.493;  % Pitch added moment of inertia (kg-m^2) - CORRECTED
    params.cw_theta = 1655.909; % Pitch radiation damping (N-m-s/rad) - CORRECTED
    params.L = 2140;        % Pitch excitation moment amplitude (N-m) - CORRECTED
    
    % Hydrostatic heave stiffness
    params.kh = params.rho * params.g * (pi * params.R_f^2);

    % *** CRUCIAL ASSUMPTIONS (Not provided in annexes) ***
    % These assumptions are necessary for the model to be solvable.
    % Assumption 1: Buoy's moment of inertia (I_M)
    % This value is not given. We adopt the value from the user's original code,
    % stating it as a necessary assumption.
    params.I_M = 2394;      % Buoy moment of inertia (kg-m^2) - ASSUMED
    % Assumption 2: Equilibrium radial position of the oscillator (Req)
    % This defines the lever arm for centrifugal and Coriolis forces.
    % We assume it is 1.0 m, which is on the same order of magnitude as the buoy radius.
    params.Req = 1.0;       % Equilibrium radial position of oscillator (m) - ASSUMED
    
    fprintf('NOTE: Using the following critical assumptions:\n');
    fprintf('  - Buoy moment of inertia (I_M) = %.1f kg·m²\n', params.I_M);
    fprintf('  - Oscillator equilibrium position (R_eq) = %.1f m\n', params.Req);
    
    % 2. GENETIC ALGORITHM SETUP
    nvars = 2; % Number of variables to optimize: [c_g1, c_g2]
    lb = [0, 0]; % Lower bounds
    ub = [100000, 100000]; % Upper bounds (as specified in user code, reasonable)

    % Fitness function handle
    fitness_fcn = @(x) fitness_power_4dof(x, params);

    % GA options - Population and generation size can be adjusted for trade-off
    % between accuracy and computation time.
    options = optimoptions('ga', ...
        'PopulationSize', 50, ...
        'MaxGenerations', 60, ...
        'EliteCount', 4, ...
        'SelectionFcn', @selectiontournament, ...
        'CrossoverFraction', 0.8, ...
        'MutationFcn', {@mutationadaptfeasible}, ...
        'Display', 'iter', ...
        'PlotFcn', {@gaplotbestf, @gaplotstopping}, ...
        'UseParallel', true); % Use parallel computing for significant speed-up

    fprintf('\nStarting Genetic Algorithm optimization with corrected parameters...\n');
    fprintf('This may take a significant amount of time.\n\n');

    % 3. RUN GENETIC ALGORITHM
    [x_opt, neg_P_max] = ga(fitness_fcn, nvars, [], [], [], [], lb, ub, [], options);
    
    P_max = -neg_P_max;
    cg1_opt = x_opt(1);
    cg2_opt = x_opt(2);

    % 4. DISPLAY RESULTS
    fprintf('\n------------------- OPTIMIZATION COMPLETE -------------------\n');
    fprintf('Optimal Linear Damping Coefficient (c_g1): %.2f N·s/m\n', cg1_opt);
    fprintf('Optimal Rotational Damping Coefficient (c_g2): %.2f N·m·s\n', cg2_opt);
    fprintf('Maximum Average Power Output (P_max): %.2f W (%.3f kW)\n', P_max, P_max/1000);
    fprintf('-------------------------------------------------------------\n');

end

% =========================================================================
%                         FITNESS AND ODE FUNCTIONS
% =========================================================================

function neg_P_avg = fitness_power_4dof(x, params)
% Fitness function for the GA. It calculates the negative average power
% for a given set of damping coefficients x = [c_g1, c_g2].

    cg1 = x(1);
    cg2 = x(2);

    % Simulation time settings
    T_period = 2 * pi / params.omega;
    t_span = [0, 40 * T_period]; % Simulate 40 periods to ensure steady state
    y0 = zeros(8, 1); % Initial conditions: [xM, vM, thM, wM, xr, vr, thS, wS]

    % Solve the system of ODEs
    ode_fcn = @(t, y) ode_system_4dof(t, y, cg1, cg2, params);
    % Use ode15s for potentially stiff systems, can be faster
    options = odeset('RelTol', 1e-4, 'AbsTol', 1e-6); 
    
    try
        [T, Y] = ode45(ode_fcn, t_span, y0, options);
    catch
        % If the solver fails (e.g., due to extreme parameter values),
        % return a very bad fitness score (equivalent to zero power).
        neg_P_avg = 1e10; 
        return;
    end

    % Isolate the steady-state part of the simulation (e.g., last 20 periods)
    steady_state_start_time = 20 * T_period;
    idx_steady = find(T >= steady_state_start_time);
    
    if length(idx_steady) < 5 % Ensure enough data points for integration
        neg_P_avg = 1e10;
        return;
    end

    T_steady = T(idx_steady);
    Y_steady = Y(idx_steady, :);

    % Extract velocities for power calculation
    omegaM_steady = Y_steady(:, 4);   % Buoy pitch angular velocity
    vr_steady = Y_steady(:, 6);       % Oscillator relative sliding velocity
    omegaS_steady = Y_steady(:, 8);   % Shaft angular velocity
    
    % Relative angular velocity for the rotational damper
    omega_rel_steady = omegaS_steady - omegaM_steady;

    % Instantaneous power from each damper
    P1_inst = cg1 * vr_steady.^2;
    P2_inst = cg2 * omega_rel_steady.^2;
    P_total_inst = P1_inst + P2_inst;

    % Average power over the steady-state period using trapezoidal integration
    P_avg = trapz(T_steady, P_total_inst) / (T_steady(end) - T_steady(1));
    
    % The GA minimizes, so we return the negative of the power
    neg_P_avg = -P_avg;
end


function dydt = ode_system_4dof(t, y, cg1, cg2, params)
% Defines the 4-DOF system of coupled non-linear ODEs.
% State vector y = [x_M, v_M, th_M, w_M, x_r, v_r, th_S, w_S]'

    % Unpack state vector for clarity
    xM = y(1);  vM = y(2); % Buoy heave position and velocity
    thM = y(3); wM = y(4); % Buoy pitch angle and angular velocity
    xr = y(5);  vr = y(6); % Oscillator relative position and velocity
    thS = y(7); wS = y(8); % Shaft absolute angle and angular velocity

    % Unpack parameters
    m = params.m; M = params.M; Ma = params.Ma;
    I_M = params.I_M; J_M = params.J_M;
    k = params.k; kt = params.kt; kh = params.kh; K_theta = params.K_theta;
    cw = params.cw; cw_theta = params.cw_theta;
    Fe = params.Fe; L = params.L; omega = params.omega;
    Req = params.Req;

    % Calculate external forces and torques at time t
    F_exc = Fe * cos(omega * t);
    L_exc = L * cos(omega * t);
    
    % Calculate relative angle and angular velocity for PTO torques
    th_rel = thS - thM;
    w_rel = wS - wM;

    % --- Equations of Motion (Accelerations) ---
    
    % Equation 1: Pitch acceleration of Buoy (ddthM)
    % (I_M + J_M) * ddthM = L_exc - L_damping - L_hydro - L_pto
    % The PTO torque on the buoy is the reaction to the torque on the shaft.
    pto_torque_on_buoy = cg2*w_rel + kt*th_rel;
    ddthM = (L_exc - cw_theta*wM - K_theta*thM - pto_torque_on_buoy) / (I_M + J_M);

    % Equation 2: Angular acceleration of Shaft (ddthS)
    % I_osc * ddthS = -L_pto - L_coriolis
    I_osc_rot = m * (Req + xr)^2; % Instantaneous moment of inertia of oscillator
    Coriolis_term = 2 * m * (Req + xr) * vr * wS;
    pto_torque_on_shaft = cg2*w_rel + kt*th_rel;
    if I_osc_rot < 1e-6 % Avoid division by zero if xr makes Req+xr -> 0
        ddthS = 0;
    else
        ddthS = (-Coriolis_term - pto_torque_on_shaft) / I_osc_rot;
    end
    
    % Equation 3 & 4: Heave (ddxM) and Sliding (ddxr) accelerations
    % We have a coupled system for linear motion:
    % (M+Ma)*ddxM = F_exc - cw*vM - kh*xM - F_pto_on_buoy
    % m*(ddxM+ddxr) = F_pto_on_oscillator
    % Where F_pto_on_buoy = -F_pto_on_oscillator.
    % Let's use the explicit forms from the derivation.
    
    % Centrifugal force on the oscillator
    F_centrifugal = m * (Req + xr) * wS^2;
    % Linear PTO force on the oscillator
    F_pto_linear = -k*xr - cg1*vr;
    
    % From oscillator's sliding EOM in the inertial frame:
    % m*(ddxM + ddxr) = F_pto_linear + F_centrifugal
    % This gives: ddxr = (F_pto_linear + F_centrifugal)/m - ddxM
    
    % From buoy's heave EOM:
    % (M+Ma)*ddxM = F_exc - cw*vM - kh*xM - (F_pto_linear + F_centrifugal)
    ddxM = (F_exc - cw*vM - kh*xM - (F_pto_linear + F_centrifugal)) / (M + Ma);
    
    % Now substitute ddxM back to find ddxr
    ddxr = (F_pto_linear + F_centrifugal)/m - ddxM;

    % Assemble the derivative vector for the ODE solver
    dydt = [
        vM;      % dxM/dt
        ddxM;    % dvM/dt
        wM;      % dthM/dt
        ddthM;   % dwM/dt
        vr;      % dxr/dt
        ddxr;    % dvr/dt
        wS;      % dthS/dt
        ddthS;   % dwS/dt
    ];
end