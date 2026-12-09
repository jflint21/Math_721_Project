% test_threshold.m  --  HBV reproduction number for the full 17-state model
% and a simulation check of the threshold.
%
% 1. Computes the reproduction number by the next-generation method at the
%    disease-free equilibrium (DFE), with inputs held at their 2016 values:
%      R_c : status-quo vaccination (2016 values)
%      R_0 : vaccination switched off
%    New infections include horizontal transmission (lambda_B * S) and
%    perinatal infection (births into A_c through m).
% 2. Finds the beta_B at which R = 1 (vaccination off), then simulates just
%    below and just above it to confirm that infection dies out below the
%    threshold and persists above it.
% Requires buildM.m, makeParams.m, makeInitialState.m.
clear; clc;

p = makeParams();
pi0 = p.pi_(0); a0 = p.alpha(0);
p.pi_ = @(t) pi0;  p.alpha = @(t) a0;          % constant demography
vb0 = p.vb(0); nuc0 = p.nuc(0);

% status quo (2016 vaccination) and vaccination off
pSQ  = p;  pSQ.vb  = @(t) vb0; pSQ.nuc  = @(t) nuc0; pSQ.nua = @(t) 0;
pOff = p;  pOff.vb = @(t) 0;   pOff.nuc = @(t) 0;    pOff.nua = @(t) 0;

Rc = reproNumber(pSQ);
R0 = reproNumber(pOff);
fprintf('Fitted beta_B = %.7f\n', p.betaB);
fprintf('  R_c (2016 vaccination)  = %.4f\n', Rc);
fprintf('  R_0 (no vaccination)    = %.4f\n\n', R0);

% ----- beta_B at which R_0 = 1 (bisection) -----
lo = p.betaB; hi = p.betaB;
while reproNumber(setBeta(pOff, hi)) < 1, hi = 2*hi; end
while reproNumber(setBeta(pOff, lo)) > 1, lo = lo/2; end
for it = 1:60
    mid = (lo + hi)/2;
    if reproNumber(setBeta(pOff, mid)) < 1, lo = mid; else, hi = mid; end
end
betaStar = (lo + hi)/2;
fprintf('Threshold beta_B* (R_0 = 1, no vaccination) = %.6f\n', betaStar);
fprintf('Fitted beta_B is %.1f%% of the threshold\n\n', 100*p.betaB/betaStar);

% ----- simulation check on either side of the threshold -----
x0 = makeInitialState();
x0([2 10]) = 0;                                  % no vaccinated (vaccination off)
x0(1) = 82709239 - sum(x0(2:8));  x0(9) = 241644101 - sum(x0(10:17));
hbvIdx = [3 4 5 6 11 12 13 14 15];
for f = [0.8 1.2]
    pt = setBeta(pOff, f*betaStar);
    xEnd = runModel(pt, x0, 0.1, 3000);
    fprintf('beta_B = %.2f x threshold (R_0 = %.3f): HBV-infected after 3000 yrs = %.4g\n', ...
            f, reproNumber(pt), sum(xEnd(hbvIdx)));
end

% ===================== local functions =====================
function q = setBeta(p, b)
    q = p; q.betaB = b;
end

function R = reproNumber(p)
% Next-generation reproduction number at the DFE (constant inputs).
    Sc=1; Vc=2; Ac=3; Cc=4; Tc=5; Dc=6; Sa=9; Va=10; Aa=11; Ca=12; Ta=13; Ba=14; Da=15;
    inf9 = [Ac Cc Tc Dc Aa Ca Ta Ba Da];        % infected compartments
    pi0 = p.pi_(0); a0 = p.alpha(0); vb = p.vb(0); nuc = p.nuc(0); nua = p.nua(0);

    % analytic DFE
    S_c = pi0*(1 - p.epsV*vb) / (p.epsV*nuc + p.mu + a0);
    V_c = (pi0*p.epsV*vb + p.epsV*nuc*S_c) / (p.mu + a0);
    S_a = a0*S_c / (p.epsV*nua + p.mu);
    V_a = (a0*V_c + p.epsV*nua*S_a) / p.mu;
    x0 = zeros(17,1); x0([Sc Vc Sa Va]) = [S_c V_c S_a V_a];
    N0 = sum(x0); Na0 = S_a + V_a;

    % F: new infections (horizontal into A_c, A_a; perinatal into A_c)
    w = zeros(17,1);
    w([Ac Aa]) = 1; w([Cc Ca]) = p.etaC; w([Tc Ta]) = p.etaT;
    w([Dc Da]) = p.etaD; w(Ba) = p.etaB;
    qper = zeros(17,1);
    qper(Aa) = p.qperiA; qper(Ca) = p.qperiC; qper(Ta) = p.qperiT;
    qper(Da) = p.qperiD; qper(Ba) = p.qperiB;
    F = zeros(17);
    F(Ac,:) = p.betaB*S_c/N0 * w' + pi0*(1 - p.epsV*vb)/Na0 * qper';
    F(Aa,:) = p.betaB*S_a/N0 * w';
    F = F(inf9, inf9);

    % J: Jacobian of the full right-hand side (central differences)
    J = zeros(17);
    for j = inf9
        d = zeros(17,1); d(j) = 1e-3;            % perturbation in people
        J(:,j) = (rhs(x0 + d, p) - rhs(x0 - d, p)) / (2e-3);
    end
    J = J(inf9, inf9);

    V = F - J;                                   % J = F - V
    R = max(abs(eig(F / V)));
end

function dx = rhs(x, p)
    [M, b] = buildM(x, p, 0);
    dx = b + M*x;
end

function xEnd = runModel(p, x0, h, T)
    x = x0;
    for n = 1:round(T/h)
        [M, b] = buildM(x, p, (n-1)*h);
        x = (eye(17) - h*M) \ (x + h*b);
    end
    xEnd = x;
end