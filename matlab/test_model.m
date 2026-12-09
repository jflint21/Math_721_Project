% test_full_model.m
p = makeParams();  p.u = @(t) 0.5;

% --- check 1: column sums ---
x0 = 100*ones(17,1);
[M, b] = buildM(x0, p, 0);
d = p.mu*ones(17,1);                 % expected death rate per compartment
d([3 11]) = d([3 11]) + p.dA;        % A
d([4 12]) = d([4 12]) + p.dC;        % C
d([5 13]) = d([5 13]) + p.dT;        % T
d([6 15]) = d([6 15]) + p.dD;        % D
d(14)     = d(14) + p.dB;            % B
colErr = sum(M,1)' + d;
disp(max(abs(colErr)))               % should be ~1e-15

% --- run the scheme ---
h = 0.01; T = 100; nSteps = round(T/h);
x = zeros(17, nSteps+1); x(:,1) = x0;
for n = 1:nSteps
    [M, b] = buildM(x(:,n), p, (n-1)*h);
    x(:,n+1) = (eye(17) - h*M) \ (x(:,n) + h*b);
end
t = (0:nSteps)*h;

% --- check 2: positivity and bounded N ---
disp(min(x(:)))                      % should be >= 0
plot(t, sum(x,1)); yline(p.pi_/p.mu, '--'); title('N(t)')