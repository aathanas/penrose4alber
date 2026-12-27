%% Is this sea state stable?  Hs = 14 m, Tp = 13 s, JONSWAP with gamma = 5.

addpath spectra
sp = jonswap('Hs', 14, 'Tp', 13, 'gamma', 5);

[Xstar, ~, ratio] = CheckPenroseCondition(sp.S, 1/(8*pi), true, [1e-3, linspace(0.02, 1, 40)], 5);

fprintf('%s; wavelength %.0f m, steepness k0*Hs/2 = %.2f\n', sp.text, sp.wavelength, sp.steepness);
fprintf('%.2f times the stability threshold\n', ratio);
if ~isempty(Xstar)
    fprintf('Unstable: disturbances longer than %.1f wavelengths = %.0f m\n', 1/Xstar, sp.wavelength/Xstar);
end
