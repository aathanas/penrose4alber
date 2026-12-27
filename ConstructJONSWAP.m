function S = ConstructJONSWAP(alpha, gamma)
%% JONSWAP spectrum of the surface elevation, in units of the peak wavenumber (k0 = 1).
%
%  S = ConstructJONSWAP(alpha, gamma)      % handle, for arrays of positive and negative k
%
%      S(k) = alpha/(2 k^3) exp(-(5/4) k^-2) gamma^exp(-(1 - sqrt(k))^2 / (2 sigma^2)),   k > 0,
%  with sigma = 0.07 for k <= 1 and 0.09 for k > 1.  Its stability does not depend on k0.
%
%  Use it with  CheckPenroseCondition(S, 1/(8*pi)).  This target includes the relation
%  between the elevation and the envelope A of the waves, int S dk = E|A|^2 / 2, and the
%  Gaussian closure.

arguments
    alpha (1,1) double {mustBePositive} = 0.02
    gamma (1,1) double {mustBeGreaterThanOrEqual(gamma, 1)} = 3.3
end

S = @(k) jonswap(k, alpha, gamma);

end


function v = jonswap(k, alpha, gamma)
v     = zeros(size(k));
m     = k > 0.05;                          % the spectrum is negligible below
x     = k(m);
sigma = 0.07 + 0.02*(x > 1);
v(m)  = alpha ./ (2*x.^3) .* exp(-1.25./x.^2) .* gamma.^exp(-(1 - sqrt(x)).^2 ./ (2*sigma.^2));
end
