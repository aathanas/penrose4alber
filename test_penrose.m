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

%% Narrow spectra: the unstable band of nearly one regular wave, X^2 < Gamma(0) q / (2 pi^2 p), and the exact ratio
for w = [0.05 0.02 0.002]
    P = @(k) 1.9^2/w * exp(-pi*k.^2/w^2);
    X = linspace(1e-3, 0.6, 121);
    [Xstar, ~, ratio] = CheckPenroseCondition(P, 8*pi, false, X);
    limit = sqrt(1.9^2/(2*pi^2));
    assert(Xstar < limit && Xstar > limit - 2*(X(2) - X(1)) - w);
    assert(abs(ratio / (1.9^2/(4*pi*w^2)) - 1) < 1e-3);
end

%% Two peaks, both signs of p*q: against the eigenvalues of the linearized equation on a large torus
two = @(C) @(k) C^2/0.1 * (exp(-pi*(k - 0.5).^2/0.01) + exp(-pi*(k + 0.5).^2/0.01));
X   = linspace(1e-3, 1.5, 60);
L   = 100;  j = (-85:85)';
for c = [0.3 1; 0.4 1; 0.6 -1; 1.5 -1; 3 -1]'
    P = two(c(1));  q = c(2);
    [Xstar, ~, ratio] = CheckPenroseCondition(P, 8*pi/q, false, X);
    G = P(j/L)/L;  band = [];
    for l = 1:round(1.2*L)                       % all the pairs (a, a-l) with a or a-l in the spectrum
        a = (j(1):j(end)+l)';  b = a - l;
        Ga = zeros(size(a));  m = a <= j(end);  Ga(m) = G(a(m) - j(1) + 1);
        Gb = zeros(size(b));  m = b >= j(1);    Gb(m) = G(b(m) - j(1) + 1);
        A = diag(4*pi^2/L^2*(a.^2 - b.^2)) + q*(Ga - Gb) * ones(1, numel(a));
        if max(imag(eig(A))) > 1e-6*sum(G), band(end+1) = l/L; end      %#ok<SAGROW>
    end
    assert(isempty(Xstar) == isempty(band) && (ratio > 1) == ~isempty(band));
    if ~isempty(band), assert(Xstar <= max(band) + 1/L && Xstar > max(band) - 2*(X(2) - X(1))); end
end

%% One peak with p*q < 0: stable
[Xstar, ~, ratio] = CheckPenroseCondition(@(k) 10*exp(-pi*k.^2/0.36^2), -8*pi, false);
assert(isempty(Xstar) && ratio == 0);
