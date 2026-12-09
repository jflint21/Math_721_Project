function p = makeParams()
% Model parameters (time in years), from the group's parameter table.
% Annual inputs are read from annual_data.xlsx and annual_vaccination_inputs.csv,
% which must be in the MATLAB current folder. beta_B is still a TODO (fitted value).

    % ----- annual data (t = years since start of 2016; 2023 values held after) -----
    D = readtable('annual_data.xlsx');
    V = readtable('annual_vaccination_inputs.csv');
    nY = height(D);
    yearIdx = @(t) min(max(floor(t) + 1, 1), nY);

    % ----- demography -----
    p.pi_   = @(t) D.Live_Births(yearIdx(t));   % NVSS live births per year
    p.mu    = 0.014012471099278358;              % Aldila 2026, Table 2
    p.alpha = @(t) D.Alpha(yearIdx(t));         % Census: pop. aged 19 / pop. aged 0-19

    % ----- transmission -----
    p.betaB = 0.2898556;     % fitted to 2016-2023 acute HBV data
    p.betaD = 0.33;                  % Aldila 2026, Table 2 (scaled)
    p.etaC  = 0.2;                   % placeholder
    p.etaT  = 0.02;                  % placeholder (10% of eta_C)
    p.etaB  = 0.02;                  % placeholder (10% of eta_C)
    p.etaD  = 0.2;                   % set equal to eta_C
    p.sigC  = 1;                     % normalization
    p.sigT  = 1;                     % neutral assumption
    p.sigB  = 1;                     % neutral assumption

    % ----- perinatal transmission by maternal state (q_X^peri) -----
    p.qperiA = 0.186;                % Nayak 1987 proxy
    p.qperiC = 0.186;                % Nayak 1987 proxy
    p.qperiD = 0.186;                % Nayak 1987 proxy
    p.qperiT = 0.0186;               % placeholder (10% of untreated)
    p.qperiB = 0.0186;               % placeholder (10% of untreated)

    % ----- natural history -----
    p.gc = 2;  p.ga = 2;             % six-month acute duration (Boivin-Champeaux 2025)
    p.pc = 0.3;                      % placeholder aggregate for 0-19
    p.pa = 0.05;                     % Boivin-Champeaux 2025
    p.xi = 0;                        % no HDV clearance

    % ----- treatment -----
    p.tauc  = 0.05;                  % placeholder
    p.taua  = 0.05;                  % placeholder
    p.kB    = 2.1666666666666665;    % 1 / (24 weeks), Hou 2026
    p.qB    = 0.19098360655737706;   % 233/1220, Hou 2026
    p.omega = 0;                     % durable-cure base case

    % ----- disease-induced death -----
    p.dA = 0;                        % no acute excess mortality
    p.dC = 0.002;                    % Aldila 2026, Table 2
    p.dT = 0.002;                    % HBV analog
    p.dB = 0.002;                    % HBV analog
    p.dD = 0.002;                    % HBV analog (no added HDV severity)

    % ----- vaccine -----
    p.epsV = 0.8;                    % Aldila 2026, Table 2

    % ----- vaccination inputs (annual data) -----
    p.vb  = @(t) V.birth_dose(yearIdx(t));      % birth-dose coverage
    p.nuc = @(t) V.nu_c(yearIdx(t));            % childhood vaccination rate
    p.nua = @(t) 0;                             % no adult vaccination

    % ----- bepirovirsen scenario (only the product e*u matters) -----
    p.e   = @(t) 1;
    p.u   = @(t) 0;                  % 0 = none; scenarios use