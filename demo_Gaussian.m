%% Stability of Gaussian spectra of increasing intensity, for p = q = 1.
%  P(k) = C^2/sigma exp(-pi k^2/sigma^2),  Gamma(y) = C^2 exp(-pi sigma^2 y^2).
%  The threshold is known exactly: C^2 = 4 pi sigma^2 p/q.

sigma  = 0.36;
target = 8*pi;
Cutoff = 3;
P = @(C) @(k) C^2/sigma * exp(-pi*k.^2/sigma^2);

CheckPenroseCondition(P(1.6), target, true, linspace(1e-3, 0.6, 60), Cutoff);

C = linspace(1, 2.2, 61);
[bandwidth, ratio] = deal(zeros(size(C)));
for i = 1:numel(C)
    [Xstar, ~, ratio(i)] = CheckPenroseCondition(P(C(i)), target, false, linspace(1e-3, 0.8, 200), Cutoff);
    if ~isempty(Xstar), bandwidth(i) = 2*Xstar; end
end
fprintf('Threshold: C = %.4f computed, %.4f exact\n', interp1(ratio, C, 1), sqrt(4*pi)*sigma);

figure('Color', 'w');
plot(C, bandwidth, 'LineWidth', 1.5);
grid on
xlabel('C');
ylabel('Bandwidth of unstable wavenumbers, 2X_*');
title('Gaussian spectra, \sigma = 0.36, p = q = 1', 'FontWeight', 'normal');
