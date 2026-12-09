% test_switchoff.m  --  each test switches off one mechanism
% Updated for state-dependent perinatal transmission and alpha(t).
% Requires buildM.m and makeParams.m in the same folder.
clear; clc;

% ----- base parameters: vaccination off, bepirovirsen on -----
p0 = makeParams();
p0.vb = @(t) 0; p0.nuc = @(t) 0; p0.nua = @(t) 0;
p0.u  = @(t) 0.5;

% ----- base initial condition: infection present; V, B, F, R start at 0 -----
x0 = zeros(17,1);
x0(1) = 10000; x0(9) = 40000;            % S_c, S_a
x0(3) = 200;   x0(11) = 500;             % A_c, A_a
x0(4) = 300;   x0(12) = 1500;            % C_c, C_a
x0(5) = 100;   x0(13) = 1000;            % T_c, T_a
x0(6) = 50;    x0(15) = 500;             % D_c, D_a

h = 0.1; T = 200;
tol = 1e-9;

% 0. vaccination off -> V_c, V_a stay 0
x = runModel(p0, x0, h, T);
report(0, 'no vaccination: V_c, V_a stay 0', max(max(x([2 10],:))) == 0);

% 1. u = 0 -> B_a, F_a stay 0
p = p0; p.u = @(t) 0;
x = runModel(p, x0, h, T);
report(1, 'u = 0: B_a, F_a stay 0', max(max(x([14 17],:))) == 0);

% 2. qB = 0 -> F_a stays 0, B_a still used
p = p0; p.qB = 0;
x = runModel(p, x0, h, T);
report(2, 'qB = 0: F_a stays 0', max(x(17,:)) == 0 && max(x(14,:)) > 0);

% 3. kB = 0 -> F_a stays 0
p = p0; p.kB = 0;
x = runModel(p, x0, h, T);
report(3, 'kB = 0: F_a stays 0', max(x(17,:)) == 0);

% 4. betaD = 0 -> total D never increases
p = p0; p.betaD = 0;
x = runModel(p, x0, h, T);
Dtot = x(6,:) + x(15,:);
report(4, 'betaD = 0: total D nonincreasing', all(diff(Dtot) <= tol*max(Dtot)));

% 5. betaB = 0 and all perinatal probabilities 0 -> total acute never increases
p = p0; p.betaB = 0;
p.qperiA = 0; p.qperiC = 0; p.qperiT = 0; p.qperiD = 0; p.qperiB = 0;
x = runModel(p, x0, h, T);
Atot = x(3,:) + x(11,:);
report(5, 'betaB = 0, q^peri = 0: total A nonincreasing', all(diff(Atot) <= tol*max(Atot)));

% 6. pc = pa = 1 -> R stays 0
p = p0; p.pc = 1; p.pa = 1;
x = runModel(p, x0, h, T);
report(6, 'pc = pa = 1: R_c, R_a stay 0', max(max(x([7 16],:))) == 0);

% 7. alpha = 0 -> total adults never increase
p = p0; p.alpha = @(t) 0;
x = runModel(p, x0, h, T);
Adults = sum(x(9:17,:), 1);
report(7, 'alpha = 0: total adults nonincreasing', all(diff(Adults) <= tol*max(Adults)));

% ===== local functions (must stay at the bottom) =====
function x = runModel(p, x0, h, T)
    nSteps = round(T/h);
    x = zeros(17, nSteps+1); x(:,1) = x0;
    for n = 1:nSteps
        [M, b] = buildM(x(:,n), p, (n-1)*h);
        x(:,n+1) = (eye(17) - h*M) \ (x(:,n) + h*b);
    end
end

function report(k, name, passed)
    if passed, s = 'PASS'; else, s = 'FAIL'; end
    fprintf('Test %d  %-45s %s\n', k, name, s);
end