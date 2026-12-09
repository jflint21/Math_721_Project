% test_endemic.m  --  endemic equilibrium checks (state-dependent perinatal model)
% Vaccination off; inputs frozen at their 2016 values so an equilibrium exists.
% Requires buildM.m, makeParams.m, makeInitialState.m.
clear; clc;

p = makeParams();
pi0 = p.pi_(0); a0 = p.alpha(0);
p.pi_ = @(t) pi0;  p.alpha = @(t) a0;          % freeze yearly inputs
p.vb = @(t) 0; p.nuc = @(t) 0; p.nua = @(t) 0; % vaccination off
p.u  = @(t) 0;                                 % no bepirovirsen

xA = makeInitialState();                       % 2016 state
xB = xA;                                       % a different start: 10x the infected
infIdx = [3 4 5 6 11 12 13 14 15];
xB(infIdx) = 10*xA(infIdx);
xB(1) = xA(1) - sum(xB([3:8]) - xA([3:8]));    % keep child total unchanged
xB(9) = xA(9) - sum(xB([11:17]) - xA([11:17]));% keep adult total unchanged

h = 0.1; T = 3000;

% ----- main run -----
[xEnd, traj] = runModel(p, xA, h, T);

% CHECK 1: settled?
k = round(100/h);
fprintf('Relative change over last 100 yrs:   %g\n', ...
        norm(traj(:,end) - traj(:,end-k), inf) / norm(traj(:,end), inf));

% CHECK 2: residual of the ODE at the final state
[M, b] = buildM(xEnd, p, T);
fprintf('Residual ||b + M x||_inf / pi:        %g\n', norm(b + M*xEnd, inf) / pi0);

% CHECK 3: step size -- start AT the settled state and run with h = 0.5
xEnd_h = runModel(p, xEnd, 0.5, 500);
fprintf('Change after 500 yrs at h = 0.5:      %g  (fixed point for any h)\n', ...
        norm(xEnd_h - xEnd, inf) / norm(xEnd, inf));

% CHECK 4: different initial condition
xEnd_B = runModel(p, xB, h, T);
fprintf('Difference from other initial state:  %g\n', ...
        norm(xEnd_B - xEnd, inf) / norm(xEnd, inf));

% ----- equilibrium summary -----
names = {'S_c','V_c','A_c','C_c','T_c','D_c','R_c','F_c', ...
         'S_a','V_a','A_a','C_a','T_a','B_a','D_a','R_a','F_a'}';
disp(table(names, xEnd, 'VariableNames', {'State','Equilibrium'}))
fprintf('HBV-infected: %.0f,  HDV: %.0f,  N: %.0f\n', ...
        sum(xEnd([3 4 5 6 11 12 13 14 15])), sum(xEnd([6 15])), sum(xEnd));

% ===== local function =====
function [xEnd, x] = runModel(p, x0, h, T)
    nSteps = round(T/h);
    x = zeros(17, nSteps+1); x(:,1) = x0;
    for n = 1:nSteps
        [M, b] = buildM(x(:,n), p, (n-1)*h);
        x(:,n+1) = (eye(17) - h*M) \ (x(:,n) + h*b);
    end
    xEnd = x(:,end);
end