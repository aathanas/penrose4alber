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
addpath spectra
for c = [1 2 3.3 5; 0.1249 0.03355 0.01558 0.00880]
    sp = jonswap('alpha', c(2), 'gamma', c(1), 'k0', 0.02);
    [~, ~, ratio] = CheckPenroseCondition(sp.S, 1/(8*pi), false, 1e-3, 5);
    assert(abs(ratio - 1) < 5e-3);
end

%% Gaussian wave spectra: threshold k0 Hs/2 = width/sqrt(2)
addpath spectra
sp = gaussian_spectrum('steepness', 0.1, 'width', 0.1, 'k0', 0.03);
[Xstar, ~, ratio] = CheckPenroseCondition(sp.S, 1/(8*pi), false, linspace(1e-3, 1, 40), 5);
assert(abs(ratio - 2) < 2e-3 && ~isempty(Xstar));

%% Two peaks: the winding number against the eigenvalues of the linearized equation
base = @(k) (exp(-k.^2/0.02) + 0.6*exp(-(k - 0.4).^2/0.02)) / 0.25;
X    = 0.03:0.09:0.9;
[~, ~, ratio] = CheckPenroseCondition(base, 8*pi, false, linspace(1e-3, 1.2, 40), 2.5);
for c = [0.9 1.1 2] / ratio
    P     = @(k) c * base(k);
    Xstar = CheckPenroseCondition(P, 8*pi, false, X, 2.5);
    h     = 0.01;                                    % torus of period 1/h
    k     = (-280:280)' * h;
    grows = false;
    for l = round(X/h)
        a = k(1+l:end);  b = k(1:end-l);
        A = diag(4*pi^2*(a.^2 - b.^2)) + (P(a) - P(b)) * h * ones(1, numel(a));
        grows = grows || max(imag(eig(A))) > 1e-7;
    end
    assert(isempty(Xstar) == ~grows);
end
