%% Tests against exact results.  Run with:  runtests('test_penrose')

%% Gaussian spectrum: threshold C^2 = 4 pi sigma^2 p/q
sigma = 0.36;
for C = [0.9 1.2 1.3 1.9]
    P = @(k) C^2/sigma * exp(-pi*k.^2/sigma^2);
    [Xstar, ~, ratio] = CheckPenroseCondition(P, 8*pi, false, linspace(1e-3, 0.8, 60), 3);
    assert(abs(ratio / (C^2/(4*pi*sigma^2)) - 1) < 1e-4);
    assert(isempty(Xstar) == (C < sqrt(4*pi)*sigma));
end

%% Lorentz spectrum a^2 w/(2 pi (k^2 + w^2)): unstable for X/2 < sqrt(4 a^2 - w^2), k0 = 1
a = 0.1;  w = 0.1;
S = @(k) a^2*w ./ (2*pi*(k.^2 + w^2));
Xstar = CheckPenroseCondition(S, 1/(8*pi), false, linspace(0.01, 0.5, 200), 40);
assert(abs(Xstar - 2*sqrt(4*a^2 - w^2)) < 5e-3);

%% JONSWAP spectra: critical alpha
for c = [1 2 3.3 5; 0.1249 0.03355 0.01558 0.00880]
    [~, ~, ratio] = CheckPenroseCondition(ConstructJONSWAP(c(2), c(1)), 1/(8*pi), false, 1e-3, 30);
    assert(abs(ratio - 1) < 5e-3);
end
