% test_convergence.m  --  observed order of convergence on the real model
% Real parameters, yearly data, and the 2016 initial state, over 20 years.
% The yearly inputs jump at the start of each year, so the ode45 reference
% is computed one year at a time (restarting at each jump), and every step
% size below divides one year exactly.
% Requires buildM.m, makeParams.m, makeInitialState.m.
clear; clc;

p  = makeParams();
x0 = makeInitialState();
T  = 20;

% ----- reference solution: ode45, restarted at each year boundary -----
opts = odeset('RelTol', 1e-12, 'AbsTol', 1e-6);
xref = x0;
for yr = 0:T-1
    [~, xr] = ode45(@(t,x) rhs(t, x, p), [yr yr+1], xref, opts);
    xref = xr(end,:)';
end

% ----- scheme at successively halved step sizes -----
hs  = 0.2 ./ 2.^(0:6);          % 0.2 ... 0.003125, each divides one year
err = zeros(size(hs));
for k = 1:numel(hs)
    xh = runScheme(p, x0, hs(k), T);
    err(k) = norm(xh - xref, inf) / norm(xref, inf);
end
order = [NaN, log2(err(1:end-1) ./ err(2:end))];
disp(table(hs', err', order', 'VariableNames', {'h','RelError','ObservedOrder'}))

figure;
loglog(hs, err, 'o-', 'LineWidth', 1.5); hold on;
loglog(hs, err(end) * (hs / hs(end)), 'k--');
xlabel('step size h (years)'); ylabel('relative error at t = 20 years');
legend('scheme', 'slope 1', 'Location', 'northwest'); grid on;
title('Convergence of the numerical scheme');
saveas(gcf, 'convergence.png');

% ===================== local functions =====================
function dx = rhs(t, x, p)
    [M, b] = buildM(x, p, t);
    dx = b + M * x;
end

function x = runScheme(p, x0, h, T)
    nSteps = round(T / h);
    x = x0;
    I17 = eye(17);
    for n = 1:nSteps
        [M, b] = buildM(x, p, (n-1)*h);
        x = (I17 - h*M) \ (x + h*b);
    end
end