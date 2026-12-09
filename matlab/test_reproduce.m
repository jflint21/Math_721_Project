% test_reproduce.m  --  reproduce the group's 2024-2033 scenario totals
% Target values: data/scenario_totals_2024_2033.csv
%
% ASSUMPTIONS (confirm with the group; change here if they differ):
%   * t = 0 is the start of 2016; projections cover t = 8 (start of 2024)
%     to t = 18 (end of 2033)
%   * after 2023, births, alpha, and vaccination are held at 2023 values
%   * birth-dose declines are phased in linearly over 2024-2028
%   * bepirovirsen (e*u) switches on at the start of 2024
%   * excess deaths are summed over 2024-2033
clear; clc;

p  = makeParams();
x0 = makeInitialState();
h  = 0.01;  T = 18;
t0 = 8;                                   % start of 2024
k0 = round(t0/h) + 1;

window = @(c) c(end) - c(k0);             % total over 2024-2033

% ----- status quo -----
base = runWithTrackers(p, x0, h, T);
hbv0 = window(base.cum.hbvDeaths);
co0  = window(base.cum.coDeaths);
fprintf('Status quo:  HBV excess deaths %.4f (target 11966.8795)\n', hbv0);
fprintf('             coinfection deaths %.4f (target 240.5061)\n\n', co0);

% ----- birth-dose declines (percentage points, phased over 5 years) -----
vbBase = p.vb;
for drop = [0.10 0.25]
    pS = p;
    pS.vb = @(t) vbBase(t) - drop * min(max((t - t0)/5, 0), 1);
    R = runWithTrackers(pS, x0, h, T);
    fprintf('Birth dose -%2.0f pp: HBV diff %+.4f, coinfection diff %+.3g\n', ...
            100*drop, window(R.cum.hbvDeaths) - hbv0, window(R.cum.coDeaths) - co0);
end
fprintf('   targets: -10 pp: +1.7016, +5.40e-05;  -25 pp: +4.2567, +1.35e-04\n\n');

% ----- bepirovirsen (e*u per year from 2024) -----
for eu = [0.10 0.30]
    pS = p;
    pS.e = @(t) 1;
    pS.u = @(t) eu * (t >= t0);
    R = runWithTrackers(pS, x0, h, T);
    fprintf('e*u = %.2f: HBV diff %+.4f, coinfection diff %+.4f\n', ...
            eu, window(R.cum.hbvDeaths) - hbv0, window(R.cum.coDeaths) - co0);
end
fprintf('   targets: 0.10: -514.1063, -0.0201;  0.30: -1312.9658, -0.0527\n');