% =========================================================================
% problem2_solution.m
% =========================================================================

clear; clc; close all;

fprintf('Solving Problem 2: Determining the termination time for dragon dance...\n');

% --- 1. Define Model Parameters ---
params.N_benches = 223;
params.N_handles = params.N_benches + 1;
params.L_head = 341;
params.L_body = 220;
params.w = 30;
params.hole_dist_from_end = 27.5;
params.v_head = 100;
params.pitch = 55;
params.b = params.pitch / (2 * pi);

d = zeros(params.N_benches, 1);
d(1) = params.L_head - 2 * params.hole_dist_from_end;
d(2:end) = params.L_body - 2 * params.hole_dist_from_end;
params.d = d;

params.theta1_0 = 16 * 2 * pi;

% --- 2. Define Objective Function ---
objFun = @(t) calculateMinClearance(t, params) - params.w;

% --- 3. Find Root Interval [tLow, tHigh] ---
fprintf('Searching for a suitable time interval...\n');
tLow = 0;
fLow = objFun(tLow);

if fLow <= 0
    error('Initial collision detected (f(0) = %.6f). Check model parameters or initial conditions.', fLow);
end

tHigh = 300;
maxSearchTime = 1000;
while objFun(tHigh) > 0
    fprintf('At t = %.1f s, minimum clearance is still greater than bench width (%.6f cm). Expanding search range.\n', tHigh, objFun(tHigh) + params.w);
    tHigh = tHigh + 50;
    if tHigh > maxSearchTime
        error('Could not find collision point within %d s. Check model or increase maxSearchTime.', maxSearchTime);
    end
end
fprintf('Found search interval: [tLow = %.2f s, tHigh = %.2f s]\n', tLow, tHigh);

% --- 4. Use Bisection Method to Precisely Solve for tEnd ---
fprintf('Using Bisection Method to precisely determine the termination time...\n');

tolerance = 1e-7; % Tolerance for fval (distance from 0)
maxIter = 200;    % Max iterations to prevent infinite loop

tEnd = (tLow + tHigh) / 2; % Initial guess
fVal = objFun(tEnd);

for iter = 1:maxIter
    if abs(fVal) < tolerance
        break; % Converged
    end

    if fVal > 0 % Root is in the right half (tHigh side)
        tLow = tEnd;
    else % fVal <= 0, Root is in the left half (tLow side)
        tHigh = tEnd;
    end
    tEnd = (tLow + tHigh) / 2;
    fVal = objFun(tEnd);
    
    % Optional: print iteration progress
    % fprintf('Iter %d: t = %.6f, f(t) = %.6f\n', iter, tEnd, fVal);
end

if iter == maxIter && abs(fVal) >= tolerance
    warning('Bisection method did not converge to specified tolerance within max iterations.');
end

fprintf('\n--------------------------------------------------\n');
fprintf('Solution Complete!\n');
fprintf('Termination Time tEnd = %.6f s\n', tEnd);
fprintf('(Min_Clearance - Bench_Width) = %.6f cm (should be close to 0)\n', fVal);
fprintf('--------------------------------------------------\n\n');

% --- 5. Calculate Final State and Output Results ---
fprintf('Calculating positions and velocities at termination time...\n');
[positions, velocities, ~] = getDragonStateAtTime(tEnd, params);

handleNames = cell(params.N_handles, 1);
handleNames{1} = 'Head(Front)';
for i = 2:(params.N_benches)
    if i == params.N_benches
        handleNames{i} = 'Tail(Front)';
    else
        handleNames{i} = sprintf('Body%d(Front)', i-1);
    end
end
handleNames{params.N_handles} = 'Tail(Rear)';

velMagnitudes = vecnorm(velocities, 2, 2);

T = table(handleNames, positions(:,1), positions(:,2), velocities(:,1), velocities(:,2), velMagnitudes, ...
    'VariableNames', {'HandleName', 'PosX_cm', 'PosY_cm', 'VelX_cm_s', 'VelY_cm_s', 'VelMagnitude_cm_s'});

writetable(T, 'result2.xlsx', 'Sheet', 'Results', 'WriteVariableNames', true);
fprintf('Full results saved to result2.xlsx\n\n');

fprintf('Positions and Velocities for selected handles at t = %.6f s:\n', tEnd);

indicesToShow = [1, 2, 52, 102, 152, 202, 224]; 

fprintf('%-18s | %15s | %15s | %15s | %15s | %15s\n', ...
    'HandleName', 'PosX (cm)', 'PosY (cm)', 'VelX (cm/s)', 'VelY (cm/s)', 'VelMag (cm/s)');
fprintf(repmat('-', 1, 106));
fprintf('\n');

for idx = indicesToShow
    fprintf('%-18s | %15.6f | %15.6f | %15.6f | %15.6f | %15.6f\n', ...
        T.HandleName{idx}, T.PosX_cm(idx), T.PosY_cm(idx), ...
        T.VelX_cm_s(idx), T.VelY_cm_s(idx), T.VelMagnitude_cm_s(idx));
end
fprintf('\n');

%% =========================================================================
% Local Functions
% =========================================================================

function [positions, velocities, thetas] = getDragonStateAtTime(t, params)
    N_handles = params.N_handles;
    b = params.b;
    v_head = params.v_head;
    d = params.d;
    theta1_0 = params.theta1_0;

    U = @(th) th .* sqrt(1 + th.^2) + asinh(th);
    UPrime = @(th) 2 * sqrt(1 + th.^2);
    
    Wt = U(theta1_0) - (2 * v_head / b) * t;
    
    theta1_t = theta1_0 - (v_head * t) / (b * sqrt(1 + theta1_0^2));
    for k = 1:20
        theta1_t_next = theta1_t - (U(theta1_t) - Wt) / UPrime(theta1_t);
        if abs(theta1_t_next - theta1_t) < 1e-9
            theta1_t = theta1_t_next;
            break;
        end
        theta1_t = theta1_t_next;
    end
    
    thetaDot1 = -v_head / (b * sqrt(1 + theta1_t^2));

    thetas = zeros(N_handles, 1);
    thetaDots = zeros(N_handles, 1);
    thetas(1) = theta1_t;
    thetaDots(1) = thetaDot1;

    for i = 2:N_handles
        thetaPrev = thetas(i-1);
        thetaDotPrev = thetaDots(i-1);
        dVal = d(i-1);

        F = @(phi, thP) b^2 * (thP.^2 + phi.^2 - 2.*thP.*phi.*cos(thP - phi)) - dVal.^2;
        dF_dPhi = @(phi, thP) 2*b^2 * (phi - thP.*cos(thP-phi) - thP.*phi.*sin(thP-phi));
        
        if abs(thetaPrev) < 1e-6 
             phiCurr = thetaPrev + dVal / b;
        else
            phiCurr = thetaPrev + dVal / (b * thetaPrev);
        end
        
        for k = 1:20
            phiCurrNext = phiCurr - F(phiCurr, thetaPrev) / dF_dPhi(phiCurr, thetaPrev);
            if abs(phiCurrNext - phiCurr) < 1e-9
                phiCurr = phiCurrNext;
                break;
            end
            phiCurr = phiCurrNext;
        end
        thetas(i) = phiCurr;
        
        thetaCurr = thetas(i);
        delta = thetaPrev - thetaCurr;
        
        dF_dThetaPrev = 2*b^2 * (thetaPrev - thetaCurr.*cos(delta) + thetaPrev.*thetaCurr.*sin(delta));
        dF_dThetaCurr = 2*b^2 * (thetaCurr - thetaPrev.*cos(delta) - thetaPrev.*thetaCurr.*sin(delta));
        
        if abs(dF_dThetaCurr) < 1e-9
            thetaDots(i) = 0;
        else
            thetaDots(i) = - (dF_dThetaPrev / dF_dThetaCurr) * thetaDotPrev;
        end
    end

    positions = zeros(N_handles, 2);
    velocities = zeros(N_handles, 2);
    
    cosTh = cos(thetas);
    sinTh = sin(thetas);
    
    positions(:,1) = b * thetas .* cosTh;
    positions(:,2) = b * thetas .* sinTh;
    
    velocities(:,1) = b * thetaDots .* (cosTh - thetas .* sinTh);
    velocities(:,2) = b * thetaDots .* (sinTh + thetas .* cosTh);
end

function minDist = calculateMinClearance(t, params)
    [positions, ~, thetas] = getDragonStateAtTime(t, params);
    
    N_benches = params.N_benches;
    minDist = inf;

    for i = 1:(N_benches)
        P1 = positions(i, :);
        P2 = positions(i+1, :);
        
        for j = 1:(i-2)
            Q1 = positions(j, :);
            Q2 = positions(j+1, :);
            
            dist = dist_segment_segment(P1, P2, Q1, Q2);
            
            if dist < minDist
                minDist = dist;
            end
        end
    end
end

function dist = dist_segment_segment(P1, P2, Q1, Q2)
    u = P2 - P1;
    v = Q2 - Q1;
    w = P1 - Q1;

    a = dot(u, u);
    b = dot(u, v);
    c = dot(v, v);
    d = dot(u, w);
    e = dot(v, w);
    D = a*c - b*b;
    
    sN = D;
    sD = D;
    tN = D;
    tD = D;

    if (D < 1e-10)
        sN = 0.0;
        sD = 1.0;
        tN = e;
        tD = c;
    else
        sN = (b*e - c*d);
        tN = (a*e - b*d);
        if (sN < 0.0)
            sN = 0.0;
            tN = e;
            tD = c;
        elseif (sN > sD)
            sN = sD;
            tN = e + b;
            tD = c;
        end
    end

    if (tN < 0.0)
        tN = 0.0;
        if (-d < 0.0)
            sN = 0.0;
        elseif (-d > a)
            sN = sD;
        else
            sN = -d;
            sD = a;
        end
    elseif (tN > tD)
        tN = tD;
        if ((-d + b) < 0.0)
            sN = 0;
        elseif ((-d + b) > a)
            sN = sD;
        else
            sN = (-d + b);
            sD = a;
        end
    end

    if abs(sN) < 1e-10
        sc = 0.0;
    else
        sc = sN / sD;
    end
    
    if abs(tN) < 1e-10
        tc = 0.0;
    else
        tc = tN / tD;
    end

    dP = w + (sc * u) - (tc * v);
    dist = norm(dP);
end