function [M, b, r] = buildM(x, p, t)
% Builds the transfer matrix M and recruitment vector b for the 17-state
% HBV/HDV model, evaluated at state x and time t.

    % ----- compartment indices -----
    Sc=1; Vc=2; Ac=3; Cc=4; Tc=5; Dc=6; Rc=7; Fc=8;
    Sa=9; Va=10; Aa=11; Ca=12; Ta=13; Ba=14; Da=15; Ra=16; Fa=17;
    DEATH = 0;

    % ----- forces of infection (old state) -----
    N = sum(x);
    if N > 0
        lamB = p.betaB/N * ( x(Ac) + x(Aa) ...
               + p.etaC*(x(Cc)+x(Ca)) + p.etaT*(x(Tc)+x(Ta)) ...
               + p.etaD*(x(Dc)+x(Da)) + p.etaB*x(Ba) );
        lamD = p.betaD/N * ( x(Dc) + x(Da) );
    else
        lamB = 0; lamD = 0;
    end

    % ----- state-dependent perinatal risk (old state) -----
    Na = sum(x([Sa Va Aa Ca Ta Ba Da Ra Fa]));
    if Na > 0
        m = ( p.qperiA*x(Aa) + p.qperiC*x(Ca) + p.qperiT*x(Ta) ...
            + p.qperiD*x(Da) + p.qperiB*x(Ba) ) / Na;
    else
        m = 0;
    end

    % ----- time-varying inputs (old time) -----
    vb    = p.vb(t);
    nuc   = p.nuc(t);
    nua   = p.nua(t);
    e     = p.e(t);
    u     = p.u(t);
    alpha = p.alpha(t);
    pit   = p.pi_(t);          % births this year

    % ----- flow table: {from, to, per-capita rate} -----
    flows = {
        % children
        Sc, Ac,    lamB;
        Sc, Vc,    p.epsV*nuc;
        Sc, Sa,    alpha;
        Sc, DEATH, p.mu;

        Vc, Va,    alpha;
        Vc, DEATH, p.mu;

        Ac, Cc,    p.pc*p.gc;
        Ac, Rc,    (1-p.pc)*p.gc;
        Ac, Aa,    alpha;
        Ac, DEATH, p.mu;
        Ac, DEATH, p.dA;

        Cc, Tc,    p.tauc;
        Cc, Dc,    p.sigC*lamD;
        Cc, Ca,    alpha;
        Cc, DEATH, p.mu;
        Cc, DEATH, p.dC;

        Tc, Dc,    p.sigT*lamD;
        Tc, Ta,    alpha;
        Tc, DEATH, p.mu;
        Tc, DEATH, p.dT;

        Dc, Tc,    p.xi;
        Dc, Da,    alpha;
        Dc, DEATH, p.mu;
        Dc, DEATH, p.dD;

        Rc, Ra,    alpha;
        Rc, DEATH, p.mu;

        Fc, Cc,    p.omega;
        Fc, Fa,    alpha;
        Fc, DEATH, p.mu;

        % adults
        Sa, Aa,    lamB;
        Sa, Va,    p.epsV*nua;
        Sa, DEATH, p.mu;

        Va, DEATH, p.mu;

        Aa, Ca,    p.pa*p.ga;
        Aa, Ra,    (1-p.pa)*p.ga;
        Aa, DEATH, p.mu;
        Aa, DEATH, p.dA;

        Ca, Ta,    p.taua;
        Ca, Da,    p.sigC*lamD;
        Ca, DEATH, p.mu;
        Ca, DEATH, p.dC;

        Ta, Ba,    e*u;
        Ta, Da,    p.sigT*lamD;
        Ta, DEATH, p.mu;
        Ta, DEATH, p.dT;

        Ba, Fa,    p.qB*p.kB;
        Ba, Ta,    (1-p.qB)*p.kB;
        Ba, Da,    p.sigB*lamD;
        Ba, DEATH, p.mu;
        Ba, DEATH, p.dB;

        Da, Ta,    p.xi;
        Da, DEATH, p.mu;
        Da, DEATH, p.dD;

        Ra, DEATH, p.mu;

        Fa, Ca,    p.omega;
        Fa, DEATH, p.mu;
    };
    assert(all([flows{:,1}] ~= [flows{:,2}]), 'A flow goes from a compartment to itself');

    % ----- assemble M -----
    M = zeros(17);
    for k = 1:size(flows,1)
        from = flows{k,1}; to = flows{k,2}; rate = flows{k,3};
        M(from,from) = M(from,from) - rate;
        if to ~= DEATH
            M(to,from) = M(to,from) + rate;
        end
    end

    % ----- recruitment (uses state-dependent m and time-varying births) -----
    b = zeros(17,1);
    b(Sc) = pit * (1 - p.epsV*vb) * (1 - m);
    b(Vc) = pit * p.epsV * vb;
    b(Ac) = pit * (1 - p.epsV*vb) * m;

    % ----- values used this step (for trackers and checks) -----
    r = struct('lamB',lamB,'lamD',lamD,'m',m,'vb',vb,'e',e,'u',u, ...
               'nuc',nuc,'nua',nua,'alpha',alpha,'pi',pit);
end