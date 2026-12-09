% test_stress.m  --  positivity at large step sizes, real model
% Compares the scheme with forward Euler at h = 1, 2, 4 over 2016-2033.
% Requires buildM.m, makeParams.m, makeInitialState.m.
clear; clc;

p  = makeParams();
p.e = @(t) 1;  p.u = @(t) 0.30;    % bepirovirsen on, so B_a is active too
x0 = makeInitialState();
T  = 18;
hBig = [1 2 4];

names = {'S_c','V_c','A_c','C_c','T_c','D_c','R_c','F_c', ...
         'S_a','V_a','A_a','C_a','T_a','B_a','D_a','R_a','F_a'};
Nbound = max(sum(x0), max(arrayfun(@(t) p.pi_(t), 0:T)) / p.mu);

% ----- reference: ode45, restarted at each year boundary -----
opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-6);
tr = []; xr = []; xs = x0;
for yr = 0:T-1
    [ty, xy] = ode45(@(t,x) rhs(t, x, p), [yr yr+1], xs, opts);
    tr = [tr; ty]; xr = [xr; xy]; xs = xy(end,:)';
end

plotComp = 3;                      % A_c: fastest-draining compartment
figure;
for k = 1:numel(hBig)
    h = hBig(k);
    [ts, xsch] = runScheme(p, x0, h, T);
    [te, xe]   = runEuler(p, x0, h, T);

    [minS, iS] = min(xsch(:)); [cS, ~] = ind2sub(size(xsch), iS);
    [minE, iE] = min(xe(:));   [cE, ~] = ind2sub(size(xe), iE);
    fprintf('h = %g\n', h);
    fprintf('  Scheme : min %12.4g (%s),  max N / bound = %.6f\n', ...
            minS, names{cS}, max(sum(xsch,1)) / Nbound);
    fprintf('  Euler  : min %12.4g (%s)', minE, names{cE});
    if any(~isfinite(xe(:))), fprintf(',  blew up (Inf/NaN)'); end
    fprintf('\n');

    subplot(numel(hBig), 1, k);
    plot(tr + 2016, xr(:,plotComp), 'k-', 'LineWidth', 1.5); hold on;
    plot(ts + 2016, xsch(plotComp,:), 'o-', 'MarkerSize', 3);
    plot(te + 2016, xe(plotComp,:), 's--', 'MarkerSize', 3);
    yline(0, ':');
    ymax = 1.5 * max(xr(:,plotComp));  ylim([-ymax, ymax]);
    title(sprintf('%s, h = %g', names{plotComp}, h));
    if k == 1, legend('reference (ode45)', 'scheme', 'forward Euler', 'Location', 'best'); end
    if k == numel(hBig), xlabel('year'); end
end
saveas(gcf, 'stress_test.png');

% ===================== local functions =====================
function dx = rhs(t, x, p)
    [M, b] = buildM(x, p, t);
    dx = b + M * x;
end

function [t, x] = runScheme(p, x0, h, T)
    nSteps = round(T / h);
    x = zeros(17, nSteps+1); x(:,1) = x0;
    for n = 1:nSteps
        [M, b] = buildM(x(:,n), p, (n-1)*h);
        x(:,n+1) = (eye(17) - h*M) \ (x(:,n) + h*b);
    end
    t = (0:nSteps) * h;
end

function [t, x] = runEuler(p, x0, h, T)
    nSteps = round(T / h);
    x = nan(17, nSteps+1); x(:,1) = x0;
    for n = 1:nSteps
        [M, b] = buildM(x(:,n), p, (n-1)*h);
        x(:,n+1) = x(:,n) + h * (b + M * x(:,n));
        if any(~isfinite(x(:,n+1))), break; end
    end
    t = (0:nSteps) * h;
end