function out = runWithTrackers(p, x0, h, T)
% Runs the scheme and accumulates outcome counts alongside the state.
%
%   out.t      time points (1 x nSteps+1)
%   out.x      state trajectory (17 x nSteps+1)
%   out.cum    struct of cumulative counts since t = 0, each 1 x nSteps+1:
%      .hbv       new HBV infections (horizontal + perinatal)
%      .chronic   new chronic HBV infections (acute -> chronic)
%      .hdv       new HDV superinfections
%      .bepi      bepirovirsen courses started
%      .cures     functional cures
%      .dDeaths   disease-induced deaths
%      .nDeaths   natural deaths
%      .doses     vaccine doses given (birth dose + routine)
%      .hbvDeaths excess deaths in HBV-only compartments (A, C, T, B)
%      .coDeaths  excess deaths in HBV/HDV coinfection (D)
%
% Each count uses the same terms as the scheme (rate at the old time x
% population at the new time x h), so counts and compartments agree exactly.
% Requires buildM with the third output r.

    % compartment indices
    Sc=1; Vc=2; Ac=3; Cc=4; Tc=5; Dc=6; Rc=7; Fc=8;
    Sa=9; Va=10; Aa=11; Ca=12; Ta=13; Ba=14; Da=15; Ra=16; Fa=17; %#ok<NASGU>

    nSteps = round(T / h);
    x = zeros(17, nSteps+1);  x(:,1) = x0;
    names = {'hbv','chronic','hdv','bepi','cures','dDeaths','nDeaths','doses','hbvDeaths','coDeaths'};
    C = zeros(numel(names), nSteps+1);      % cumulative counts, one row per outcome
    I17 = eye(17);

    for n = 1:nSteps
        tn = (n-1) * h;
        [M, b, r] = buildM(x(:,n), p, tn);
        xn = (I17 - h*M) \ (x(:,n) + h*b);   % new state x^{n+1}
        x(:,n+1) = xn;

        % ----- flows during this step -----
        hbv     = h * ( r.lamB*(xn(Sc) + xn(Sa)) + b(Ac) );          % b(Ac) = perinatal Pi_A
        chronic = h * ( p.pc*p.gc*xn(Ac) + p.pa*p.ga*xn(Aa) );
        hdv     = h * r.lamD * ( p.sigC*(xn(Cc) + xn(Ca)) ...
                               + p.sigT*(xn(Tc) + xn(Ta)) ...
                               + p.sigB*xn(Ba) );
        bepi    = h * r.e * r.u * xn(Ta);
        cures   = h * p.qB * p.kB * xn(Ba);
        dDeaths = h * ( p.dA*(xn(Ac) + xn(Aa)) + p.dC*(xn(Cc) + xn(Ca)) ...
                      + p.dT*(xn(Tc) + xn(Ta)) + p.dD*(xn(Dc) + xn(Da)) ...
                      + p.dB*xn(Ba) );
        nDeaths = h * p.mu * sum(xn);
        doses   = h * ( r.pi*r.vb + r.nuc*xn(Sc) + r.nua*xn(Sa) );
        hbvDeaths = h * ( p.dA*(xn(Ac) + xn(Aa)) + p.dC*(xn(Cc) + xn(Ca)) ...
                        + p.dT*(xn(Tc) + xn(Ta)) + p.dB*xn(Ba) );   % HBV-only excess deaths
        coDeaths  = h * p.dD*(xn(Dc) + xn(Da));                      % coinfection excess deaths

        C(:,n+1) = C(:,n) + [hbv; chronic; hdv; bepi; cures; dDeaths; nDeaths; doses; hbvDeaths; coDeaths];
    end

    out.t = (0:nSteps) * h;
    out.x = x;
    for k = 1:numel(names)
        out.cum.(names{k}) = C(k,:);
    end
end