pi_ = 10; beta = 0.0002; mu = 0.01; gamma = 0.2; delta = 0.01;
h = 0.2; T = 1000; nSteps = round(T/h);
hs = [0.8 0.4 0.2 0.1 0.05 0.025 0.0125];
x = zeros(3, nSteps+1);
x(:,1) = [990; 10; 0];
b = [pi_; 0; 0];

for n = 1:nSteps
    S = x(1,n); I = x(2,n);
    lam = beta*I;                       % force of infection, frozen at step n
    M = [-(lam+mu),          0,       0;
           lam,   -(gamma+mu+delta),  0;
             0,           gamma,     -mu];
    x(:,n+1) = (eye(3) - h*M) \ (x(:,n) + h*b);
end

t = 0:h:T;
plot(t, x'); legend('S','I','R');
min(x(:))          % never negative, for any h