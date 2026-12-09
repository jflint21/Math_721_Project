% test_trackers.m  --  checks the outcome trackers against population bookkeeping
clear; clc;

p  = makeParams();          % status quo: real vaccination data, no bepirovirsen
x0 = makeInitialState();    % start of 2016

h = 0.01;
T = 18;                     % 2016 through the end of 2033

% ----- run with and without bepirovirsen -----
base = runWithTrackers(p, x0, h, T);          % no bepirovirsen (u = 0)

pB = p;  pB.u = @(t) 0.30 * (t >= 8);         % e*u = 0.30 per year from 2024 onward
scen = runWithTrackers(pB, x0, h, T);

% ----- CHECK: population bookkeeping must balance -----
% N(end) = N(0) + births - disease deaths - natural deaths
for run = {base, scen}
    R = run{1};
    N = sum(R.x, 1);
    births = h * sum(arrayfun(@(t) p.pi_(t), R.t(1:end-1)));
    balance = N(end) - ( N(1) + births - R.cum.dDeaths(end) - R.cum.nDeaths(end) );
    fprintf('Bookkeeping error: %g people  (relative to N: %g)\n', balance, balance/N(end));
end

% ----- a few outcomes, 2024-2033 (t = 8 to 18) -----
k8 = round(8/h) + 1;
fprintf('\nBepirovirsen courses started 2024-2033: %.0f\n', ...
        scen.cum.bepi(end) - scen.cum.bepi(k8));
fprintf('HDV superinfections 2024-2033: no drug %.1f, with drug %.1f\n', ...
        base.cum.hdv(end) - base.cum.hdv(k8), scen.cum.hdv(end) - scen.cum.hdv(k8));
fprintf('(placeholder beta_B -- not comparable to the paper until the fitted value is used)\n');