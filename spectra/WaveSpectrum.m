function sp = WaveSpectrum(name, shape, options)
%% Common part of the functions in spectra/: scaling of a unidirectional wave spectrum.
%
%  sp = WaveSpectrum(name, shape, options)
%
%  shape(k) is the spectrum for k0 = 1, up to a factor; options has the fields alpha (that
%  factor) or Hs, k0 or Tp, and cutoff.
%
%  Stability.  Use  CheckPenroseCondition(sp.S, 1/(8*pi)).  In deep water, the envelope A of the
%  elevation eta = Re(A exp(i(k0 x - omega0 t))) satisfies the cubic Schroedinger equation.
%  Measuring lengths in 1/k0, times in 1/omega0 (omega0^2 = g k0) and amplitudes in 1/k0, the
%  covariance of A satisfies the Alber equation with p = 1/8, q = 1 and a background of spectrum
%  2 S, because int S dk = E(eta^2) = E|A|^2 / 2.  The target 1/(8 pi) includes all this; see
%  Notes.pdf.  The stability does not depend on k0, which only sets the units.
%
%  alpha and Hs refer to the whole spectrum.  The cutoff then removes the end of the tail (for
%  JONSWAP a few percent of the energy; the effect on the stability threshold is below 0.1%).
%
%  Fields: S(k), dimensionless, for k in units of k0; scale; and k0, wavelength, period,
%  Hs in units of m and s; steepness = k0*Hs/2.

g = 9.81;
assert(isempty(options.k0) ~= isempty(options.Tp), '[%s] Give either k0 (in 1/m) or Tp (in s).', name);
assert(isempty(options.alpha) ~= isempty(options.Hs), '[%s] Give the intensity: alpha or Hs (see help).', name);
k0 = options.k0;
if isempty(k0), k0 = (2*pi/options.Tp)^2 / g; end
c = options.cutoff;
assert(c(2) > c(1) && c(1) > 1, '[%s] cutoff must be increasing and larger than 1.', name);
for v = {k0, options.alpha, options.Hs}
    assert(isempty(v{1}) || (isscalar(v{1}) && isfinite(v{1}) && v{1} > 0), ...
        '[%s] All the parameters must be positive numbers.', name);
end

base  = @(k) positive(k, @(x) shape(x) .* taper((x - c(1)) / (c(2) - c(1))), c(2));
x     = [linspace(0, 10, 1e5), logspace(1, 3, 1e4)];
total = trapz(unique(x), positive(unique(x), shape, inf));    % int S dk for scale 1, no cutoff
if isempty(options.alpha), scale = (options.Hs*k0)^2 / 16 / total; else, scale = options.alpha; end

sp.type       = 'spectrum';
sp.name       = name;
sp.scale      = scale;
sp.S          = @(k) scale * base(k);
sp.cutoff     = c;
sp.k0         = k0;
sp.wavelength = 2*pi / k0;
sp.period     = 2*pi / sqrt(g*k0);
sp.Hs         = 4 * sqrt(scale*total) / k0;
sp.steepness  = k0 * sp.Hs / 2;

end


function v = positive(k, f, largest)
v    = zeros(size(k));
m    = k > 0.05 & k < largest;
v(m) = f(k(m));
end

function w = taper(z)
% 1 for z <= 0, 0 for z >= 1, infinitely smooth in between.
w    = double(z <= 0);
m    = z > 0 & z < 1;
w(m) = 1 ./ (1 + exp(1./(1 - z(m)) - 1./z(m)));
end
