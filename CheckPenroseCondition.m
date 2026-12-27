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
%
%  INPUT
%    P          handle of the spectrum, for arrays of positive and negative k
%    target     see above (default 8*pi: p = q = 1)
%    plot_flag  1 to plot the curves S_X (default: 1 if there are no outputs)
%    X          wavenumbers to be checked (default: 60 values between 1e-3 and 1.5)
%    Cutoff     P is negligible for |k| > Cutoff (default 9)
%  OUTPUT
%    Xstar      largest unstable wavenumber among X; empty if the spectrum is stable
%    fig1       handle of the figure, if plotted
%    ratio      intensity of the spectrum relative to the threshold: P/ratio is critical
%
%  METHOD.  X is unstable if the closed curve S_X(t) = H[D_X P](t) - i D_X P(t) winds around the
%  target, where D_X P(k) = (P(k+X/2) - P(k-X/2))/X and H is the Hilbert transform.  The
%  curve crosses the real axis at the zeros k* of D_X P, at the points
%      h = (1/pi) int D_X P(k) / (k* - k) dk,
%  which is not a singular integral.  The winding number is the number of crossings to the
%  right of the target with D_X P decreasing, minus those with D_X P increasing.

arguments
    P         function_handle
    target    (1,1) double {mustBePositive} = 8*pi
    plot_flag logical = []
    X         (1,:) double {mustBePositive} = linspace(1e-3, 1.5, 60)
    Cutoff    (1,1) double {mustBePositive} = 9
end

if isempty(plot_flag), plot_flag = nargout == 0; end

unstable = false(size(X));
largest  = 0;
for i = 1:numel(X)
    [h, direction] = crossings(P, X(i), Cutoff);
    unstable(i)    = sum(direction(h > target)) > 0;
    largest        = max([largest, h]);
end
Xstar = max(X(unstable));
ratio = largest / target;

fig1 = [];
if plot_flag, fig1 = plotCurves(P, target, X, unstable, Cutoff); end
if nargout == 0
    if isempty(Xstar), text = 'Penrose-stable'; else, text = sprintf('Penrose-unstable for X up to %.3g', Xstar); end
    fprintf('[CheckPenroseCondition] %s; %.3g times the threshold.\n', text, ratio);
    clear Xstar fig1 ratio
end

end


function [h, direction] = crossings(P, X, Cutoff)
% Points where S_X crosses the real axis, and their directions (+1 or -1).
k  = linspace(-Cutoff - X/2, Cutoff + X/2, 20001);
dk = k(2) - k(1);
k  = k + 0.37*dk;                                 % so that no zero falls on the grid
km = (k(1:end-1) + k(2:end)) / 2;
D  = @(k) (P(k + X/2) - P(k - X/2)) / X;
d  = D(k);
d(abs(d) < 1e-10*max(abs(d))) = 0;                % ignore roundoff in the tails
dm = D(km);
zero = find(d(1:end-1) .* d(2:end) < 0);
h    = zeros(size(zero));
for j = 1:numel(zero)
    i    = zero(j);
    ks   = k(i) - dk * d(i) / (d(i+1) - d(i));
    f    = dm ./ (ks - km);
    f(i) = -(d(i+1) - d(i)) / dk;                 % limit at k = k*
    h(j) = sum(f) * dk / pi;
end
direction = -sign(d(zero+1) - d(zero));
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
