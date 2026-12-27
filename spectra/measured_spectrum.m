function sp = measured_spectrum(file, options)
%% Spectrum given by a table of measured values.
%
%  sp = measured_spectrum('my_buoy.csv');
%
%  The file has two columns: the frequency f in Hz and the variance density E(f) in m^2/Hz,
%  or, with 'variable', 'wavenumber', k in 1/m and S(k) in m^3.  Header lines are skipped.
%  Values in between are interpolated (monotone cubic); outside the table, the spectrum is 0.
%  The peak wavenumber k0 is the maximum of S(k), unless it is given.
%
%    k0       reference wavenumber, in 1/m (default: the peak of the spectrum)
%    cutoff   the spectrum is brought smoothly to zero between cutoff(1)*k0 and cutoff(2)*k0

arguments
    file char
    options.variable char {mustBeMember(options.variable, {'frequency', 'wavenumber'})} = 'frequency'
    options.k0       double = []
    options.cutoff   (1,2) double {mustBePositive} = [3 5]
end

data = readmatrix(file);
data = sortrows(data(all(isfinite(data(:,1:2)), 2) & data(:,1) > 0, 1:2));
assert(size(data, 1) >= 5, '[measured_spectrum] %s has fewer than 5 valid rows.', file);
assert(all(data(:,2) >= 0), '[measured_spectrum] %s contains negative values.', file);
k = data(:,1);
S = data(:,2);
if strcmp(options.variable, 'frequency')
    g     = 9.81;                                     % omega^2 = g k;  S(k) dk = E(f) df
    omega = 2*pi*data(:,1);
    k     = omega.^2 / g;
    S     = data(:,2) * g ./ (4*pi*omega);
end
if isempty(options.k0)
    [~, i]     = max(S);
    options.k0 = k(i);
end
k0    = options.k0;
table_ = griddedInterpolant(k/k0, S*k0^3, 'pchip', 'none');
o     = struct('alpha', 1, 'Hs', [], 'k0', k0, 'Tp', [], 'cutoff', options.cutoff);
sp    = WaveSpectrum('measured_spectrum', @(x) zeroOutside(table_(x)), o);
[~, name, ext] = fileparts(file);
sp.text = sprintf('measured spectrum from %s%s', name, ext);

end

function v = zeroOutside(v)
v(isnan(v)) = 0;
end
