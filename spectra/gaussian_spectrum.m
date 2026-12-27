function sp = gaussian_spectrum(options)
%% Gaussian spectrum around the peak wavenumber k0 (a narrow swell).
%
%  sp = gaussian_spectrum('Hs', 3, 'Tp', 14, 'width', 0.1);
%
%      S(k) = Hs^2/16 * exp(-(k - k0)^2 / (2 w^2)) / (w sqrt(2 pi)),   w = width * k0.
%
%    width  standard deviation of the wavenumber, relative to k0 (up to 0.3)
%    Hs     significant wave height, in m; or steepness = k0*Hs/2
%    k0     peak wavenumber, in 1/m; or Tp, peak period, in s

arguments
    options.Hs        double = []
    options.steepness double = []
    options.width     (1,1) double {mustBePositive, mustBeLessThanOrEqual(options.width, 0.3)} = 0.1
    options.k0        double = []
    options.Tp        double = []
    options.cutoff    (1,2) double {mustBePositive} = [3 5]
end

w     = options.width;
shape = @(k) exp(-(k - 1).^2 / (2*w^2)) / (w*sqrt(2*pi));        % integral 1
options.alpha = [];
if ~isempty(options.steepness)
    assert(isempty(options.Hs), '[gaussian_spectrum] Give either Hs or steepness.');
    options.alpha = options.steepness^2 / 4;                     % m0 k0^2 = (Hs k0)^2/16
end
sp      = WaveSpectrum('gaussian_spectrum', shape, options);
sp.text = sprintf('Gaussian spectrum with relative width %.3g', w);

end
