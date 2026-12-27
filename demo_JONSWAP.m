%% Stability of JONSWAP spectra: one example, and the diagram in the (gamma, alpha) plane.

target = 1/(8*pi);                         % see ConstructJONSWAP
X      = [1e-3, linspace(0.02, 1.5, 40)];
Cutoff = 30;

CheckPenroseCondition(ConstructJONSWAP(0.03, 5), target, true, X, Cutoff);

%% The ratio to the threshold is proportional to alpha: one check gives the critical alpha
gamma    = linspace(1, 7, 25);
critical = zeros(size(gamma));
for i = 1:numel(gamma)
    [~, ~, ratio] = CheckPenroseCondition(ConstructJONSWAP(1, gamma(i)), target, false, X(1:10), Cutoff);
    critical(i)   = 1 / ratio;
end

figure('Color', 'w');
semilogy(gamma, critical, 'LineWidth', 1.5);
grid on
xlabel('\gamma');
ylabel('\alpha');
title('Critical \alpha of JONSWAP spectra: unstable above the curve', 'FontWeight', 'normal');
