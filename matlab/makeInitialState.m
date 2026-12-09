function x0 = makeInitialState()
% Initial state for the start of 2016 (t = 0), from initial_state_2016.csv.
% S_c and S_a are the remainders in each age group, using the 2016
% population totals in annual_data.xlsx (as described in the paper).

    % compartment order: Sc Vc Ac Cc Tc Dc Rc Fc Sa Va Aa Ca Ta Ba Da Ra Fa
    x0 = zeros(17,1);
    x0(2)  = 60741665;   % V_c
    x0(3)  = 1145;       % A_c
    x0(4)  = 6080;       % C_c
    x0(5)  = 2026;       % T_c
    x0(6)  = 165;        % D_c
    x0(7)  = 82709;      % R_c
    x0(8)  = 0;          % F_c
    x0(10) = 60411025;   % V_a
    x0(11) = 9232;       % A_a
    x0(12) = 532825;     % C_a
    x0(13) = 177608;     % T_a
    x0(14) = 0;          % B_a
    x0(15) = 14499;      % D_a
    x0(16) = 4832882;    % R_a
    x0(17) = 0;          % F_a

    Nc2016 = 82709239;   % children, 2016
    Na2016 = 241644101;  % adults, 2016
    x0(1) = Nc2016 - sum(x0(2:8));    % S_c = 21,875,449
    x0(9) = Na2016 - sum(x0(10:17));  % S_a = 175,666,030
end