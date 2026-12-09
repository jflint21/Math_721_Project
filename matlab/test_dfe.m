% test_dfe.m  --  disease-free test (state-dependent perinatal transmission)
% Inputs are frozen at their 2016 values so that the disease-free
% equilibrium is defined. No perinatal switch-off is needed: with no
% infected adults, m = 0 automatically.
% Requires buildM.m and makeParams.m in the same folder.
clear; clc;

p = makeParams();

% ----- freeze the yearly inputs at their 2016 values -----
pi0 = p.pi_(0); a0 = p.alpha(0); vb0 = p.vb(0); nuc0 = p.nuc(0); nua0 = p.nua(0);
p.pi_ = @(t) pi0;  p.alpha = @(t) a0;  p.vb = @(t) vb0;
p.nuc = @(t) nuc0; p.nua = @(t) nua0;

% ----- initial condition: susceptibles only, no infection -----
% (2016 age-group totals, all susceptible)
x0 = zeros(17,1);
x0(1) = 82709239;        % S_c
x0(9) = 241644101;       % S_a

% ----- run the scheme for a long time -----
h = 0.1; T = 3000; nSteps = round(T/h);
x = zeros(17, nSteps+1); x(:,1) = x0;
mMax = 0;
for n = 1:nSteps
    [M, b, r] = buildM(x(:,n), p, (n-1)*h);
    mMax = max(mMax, r.m);
    x(:,n+1) = (eye(17) - h*M) \ (x(:,n) + h*b);
end
t = (0:nSteps)*h;

% ----- CHECK 1: infected compartments stay exactly zero, and m stays zero -----
infected = [3 4 5 6 11 12 13 14 15];   % A_c C_c T_c D_c A_a C_a T_a B_a D_a
fprintf('Max infected value ever: %g  (should be 0)\n', max(max(x(infected,:))));
fprintf('Max perinatal risk m ever: %g  (should be 0)\n', mMax);

% ----- CHECK 2: compare to the analytic disease-free equilibrium -----
Sc = pi0*(1 - p.epsV*vb0) / (p.epsV*nuc0 + p.mu + a0);
Vc = (pi0*p.epsV*vb0 + p.epsV*nuc0*Sc) / (p.mu + a0);
Sa = a0*Sc / (p.epsV*nua0 + p.mu);
Va = (a0*Vc + p.epsV*nua0*Sa) / p.mu;

numeric  = x([1 2 9 10], end);
analytic = [Sc; Vc; Sa; Va];
disp(table({'S_c';'V_c';'S_a';'V_a'}, numeric, analytic, abs(numeric-analytic), ...
     abs(numeric-analytic)./analytic, ...
     'VariableNames', {'State','Simulated','Analytic','AbsDiff','RelDiff'}))

% ----- CHECK 3: total population converges to pi/mu -----
fprintf('N at end: %.6f   pi/mu: %.6f   relative diff: %g\n', ...
        sum(x(:,end)), pi0/p.mu, abs(sum(x(:,end)) - pi0/p.mu)/(pi0/p.mu));

% ----- plot -----
plot(t, x([1 2 9 10],:)'); legend('S_c','V_c','S_a','V_a');
xlabel('years'); title('Disease-free run (inputs frozen at 2016 values)');