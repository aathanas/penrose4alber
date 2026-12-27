function sp = jonswap(options)
%% JONSWAP spectrum of a unidirectional sea state in deep water.
%
%  sp = jonswap('alpha', 0.016, 'gamma', 3.3, 'k0', 0.024);
%  sp = jonswap('Hs', 12, 'Tp', 13, 'gamma', 3.3);
%
%      S(k) = alpha/(2 k^3) exp(-(5/4) (k0/k)^2) gamma^exp(-(1 - sqrt(k/k0))^2 / (2 sigma^2)),
%  with sigma = 0.07 for k <= k0 and 0.09 for k > k0; int S dk = Hs^2/16.
%
%    alpha  intensity                       gamma  peakedness (1: Pierson-Moskowitz)
%    k0     peak wavenumber, in 1/m         Hs     significant wave height, in m
%    Tp     peak period, in s               cutoff the spectrum is brought smoothly to zero
%                                                  between cutoff(1)*k0 and cutoff(2)*k0
%  Give either alpha or Hs, and either k0 or Tp.  k0 only matters for the conversion to
%  meters and seconds: see WaveSpectrum.

arguments
    options.alpha  double = []
    options.Hs     double = []
    options.gamma  (1,1) double {mustBeGreaterThanOrEqual(options.gamma, 1)} = 3.3
    options.k0     double = []
    options.Tp     double = []
    options.cutoff (1,2) double {mustBePositive} = [3 5]
end

g     = options.gamma;
sigma = @(k) 0.07 + 0.02*(k > 1);
shape = @(k) exp(-1.25./k.^2) ./ (2*k.^3) .* g.^exp(-(1 - sqrt(k)).^2 ./ (2*sigma(k).^2));
sp    = WaveSpectrum('jonswap', shape, options);
sp.alpha = sp.scale;
sp.gamma = g;
sp.text  = sprintf('JONSWAP spectrum with alpha = %.4g, gamma = %.3g', sp.alpha, g);

end
