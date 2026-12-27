function [Xstar, fig1, ratio] = CheckPenroseCondition(P, target, plot_flag, X, Cutoff)
%% Check the Penrose stability condition of the Alber equation for a given spectrum.
%
%  Xstar = CheckPenroseCondition(P, target)
%  [Xstar, fig1, ratio] = CheckPenroseCondition(P, target, plot_flag, X, Cutoff)
%
%  For the equation in the form
%      i u_t + p (Delta_x - Delta_y) u + q (V(x,t) - V(y,t)) (Gamma(x-y) + u) = 0,   V(x,t) = u(x,x,t),
%  with P(k) the Fourier transform of Gamma, P(k) = int Gamma(y) exp(-2 pi i k y) dy, use
%      target = 8*pi*p/q.
%  If the equation is written with p/2 instead of p, as in Kinetic and Related Models 13 (2020)
%  703-737, use target = 4*pi*p/q.
%  For ocean waves, with sp one of the functions in spectra/, use
%      CheckPenroseCondition(sp.S, 1/(8*pi)).
%  The target is negative if p*q < 0 (defocusing); then one peak is always stable, and two can be unstable.
%
%  INPUT
%    P          handle of the spectrum, for arrays of positive and negative k
%    target     see above (default 8*pi: p = q = 1)
%    plot_flag  1 to plot the curves S_X (default: 1 if there are no outputs)
%    X          wavenumbers to be checked (default: 60 values between 1e-3 and 1.5)
%    Cutoff     P is negligible for |k| > Cutoff (default 9).  The part of [-Cutoff, Cutoff] where P
%               is not negligible is found, and the computation is fitted to it.
%  OUTPUT
%    Xstar      largest unstable wavenumber among X; empty if the spectrum is stable
%    fig1       handle of the figure, if plotted
%    ratio      intensity of the spectrum relative to the threshold: P/ratio is critical.  It includes
%               the limit of long disturbances, X -> 0, whatever X is.
%
%  METHOD.  X is unstable if the closed curve S_X(t) = H[D_X P](t) - i D_X P(t) winds around the
%  target, where D_X P(k) = (P(k+X/2) - P(k-X/2))/X and H is the Hilbert transform.  The
%  curve crosses the real axis at the zeros k* of D_X P, at the points
%      h = (1/pi) int D_X P(k) / (k* - k) dk,
%  which is not a singular integral.  The winding number is the number of crossings to the
%  right of the target with D_X P decreasing, minus those with D_X P increasing.  Two cases need care:
%   - D_X P vanishes on an interval between a positive and a negative part (narrow spectra, separate
%     peaks).  There the curve runs along the real axis and turns back; its tip counts as the crossing.
%   - The curve passes through 0 as t -> +-infinity.  For a negative target this is one more crossing.
%  The results agree with the eigenvalues of the linearized equation on a large torus: see test_penrose.

arguments
    P         function_handle
    target    (1,1) double {mustBeNonzero} = 8*pi
    plot_flag logical = []
    X         (1,:) double {mustBePositive} = linspace(1e-3, 1.5, 60)
    Cutoff    (1,1) double {mustBePositive} = 9
end

if isempty(plot_flag), plot_flag = nargout == 0; end

[a, b] = support(P, Cutoff);
unstable = false(size(X));
largest  = 0;
for i = 0:numel(X)
    if i == 0                                     % long disturbances: only for the ratio
        h = crossings(P, 0, a, b);
    else
        [h, direction] = crossings(P, X(i), a, b);
        if target < 0, h(end+1) = 0; direction(end+1) = -1; end         %#ok<AGROW>  the curve passes through 0
        unstable(i)    = sum(direction(h > target)) ~= 0;
    end
    largest = max([largest, h/target]);
end
Xstar = max(X(unstable));
ratio = largest;

fig1 = [];
if plot_flag, fig1 = plotCurves(P, target, X, unstable, max(abs([a b]))); end
if nargout == 0
    if isempty(Xstar), text = 'Penrose-stable'; else, text = sprintf('Penrose-unstable for X up to %.3g', Xstar); end
    fprintf('[CheckPenroseCondition] %s; %.3g times the threshold.\n', text, ratio);
    clear Xstar fig1 ratio
end

end


function [a, b] = support(P, Cutoff)
% Interval that contains the spectrum.
k   = linspace(-Cutoff, Cutoff, 400001);
p   = abs(P(k));
big = find(p > 1e-12 * max(p));
assert(~isempty(big), '[CheckPenroseCondition] The spectrum vanishes on [-Cutoff, Cutoff].');
pad = 0.02 * (k(big(end)) - k(big(1))) + 2*(k(2) - k(1));
a   = max(-Cutoff, k(big(1)) - pad);
b   = min( Cutoff, k(big(end)) + pad);
end

function [h, direction] = crossings(P, X, a, b)
% Points where S_X crosses the real axis, and their directions (+1 or -1).  X = 0: the limit X -> 0.
k  = linspace(a - X/2, b + X/2, 20001);
dk = k(2) - k(1);
k  = k + 0.37*dk;                                 % so that no zero falls on the grid
km = (k(1:end-1) + k(2:end)) / 2;
if X == 0, D = @(k) (P(k + dk/2) - P(k - dk/2)) / dk; else, D = @(k) (P(k + X/2) - P(k - X/2)) / X; end
d  = D(k);
d(abs(d) < 1e-10*max(abs(d))) = 0;                % ignore roundoff in the tails
dm = D(km);
dm(abs(dm) < 1e-13*max(abs(dm))) = 0;
s  = sign(d);
[h, direction] = deal([]);
for i = find(s(1:end-1) .* s(2:end) < 0)          % simple zeros
    ks = k(i) - dk * d(i) / (d(i+1) - d(i));
    f  = dm ./ (ks - km);
    f(i) = -(d(i+1) - d(i)) / dk;                 % limit at k = k*
    h(end+1)         = sum(f) * dk / pi;          %#ok<AGROW>
    direction(end+1) = -s(i+1);                   %#ok<AGROW>
end
nz = find(s ~= 0);
for g = find(diff(nz) > 1 & s(nz(1:end-1)) .* s(nz(2:end)) < 0)        % sign changes through an interval of zeros
    in = nz(g)+1 : nz(g+1)-1;
    in = in(unique(round(linspace(1, numel(in), min(numel(in), 400)))));
    v  = arrayfun(@(x) sum(dm ./ (x - km)) * dk / pi, k(in));
    if s(nz(g)) > 0, h(end+1) = min(v); else, h(end+1) = max(v); end   %#ok<AGROW>  the tip of the curve
    direction(end+1) = s(nz(g));                  %#ok<AGROW>
end
end


function f = plotCurves(P, target, X, unstable, Cutoff)
f     = figure('Color', 'w');
ax    = axes(f);
hold(ax, 'on');
t     = linspace(-Cutoff - max(X), Cutoff + max(X), 4000);
shown = unique(round(linspace(1, numel(X), min(12, numel(X)))));
for i = shown
    D = @(k) (P(k + X(i)/2) - P(k - X(i)/2)) / X(i);
    S = AdaptiveSpectralHilbertTransform(D, t) - 1i*D(t);
    if unstable(i), color = [0.86 0.24 0.24]; else, color = [0.45 0.45 0.45]; end
    plot(ax, real([S S(1)]), imag([S S(1)]), '-', 'Color', color);
end
plot(ax, target, 0, 'bs', 'MarkerFaceColor', 'b', 'MarkerSize', 8);
grid(ax, 'on');
xlabel(ax, 'H[D_XP]');
ylabel(ax, '-D_XP');
title(ax, 'Curves S_X (red: unstable wavenumber X) and target (blue)', 'FontWeight', 'normal');
end
