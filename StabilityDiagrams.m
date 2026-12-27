function StabilityDiagrams(scatter_file)
%% Stability diagrams of ocean wave spectra; saved in diagrams/.
%
%  StabilityDiagrams()
%  StabilityDiagrams(scatter_file)     % also shows the sea states of a scatter diagram
%
%    jonswap_gamma_alpha.png    JONSWAP spectra, by peakedness gamma and intensity alpha
%    jonswap_Tp_Hs.png          the same, by peak period and significant wave height
%    gaussian_width.png         Gaussian spectra, by width and steepness
%    critical_alpha.csv         the threshold as a table: gamma, alpha, steepness k0*Hs/2
%
%  Spectra above a curve are Penrose-unstable (a priori, linear stability analysis).
%  scatter_file: .mat file with a table that has the columns alpha, gamma, p (likelihood).

arguments
    scatter_file char = ''
end

here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here, 'spectra'));
out  = fullfile(here, 'diagrams');
ink  = [0.1 0.1 0.1];
gray = [0.5 0.5 0.5];
blue = [51 140 237; 37 112 205; 23 87 172; 14 61 126] / 255;

%% JONSWAP: the ratio to the threshold is proportional to alpha, so one check per gamma is enough
gamma = (1:0.1:7)';
[alpha, steepness] = deal(zeros(size(gamma)));
for i = 1:numel(gamma)
    alpha(i)     = critical(gamma(i));
    steepness(i) = jonswap('alpha', alpha(i), 'gamma', gamma(i), 'k0', 1).steepness;
end
writetable(table(gamma, round(alpha, 5), round(steepness, 4), 'VariableNames', {'gamma', 'alpha', 'steepness'}), ...
    fullfile(out, 'critical_alpha.csv'));

[f, ax] = newFigure();
set(ax, 'YScale', 'log');
patch(ax, [gamma; flipud(gamma)], [0.85*alpha; 1.15*flipud(alpha)], [0.88 0.88 0.88], 'EdgeColor', 'none', ...
    'DisplayName', 'within 15% of the threshold');
plot(ax, gamma, alpha, '-', 'Color', ink, 'LineWidth', 1.8, 'DisplayName', 'threshold');
for s = [0.1 0.2 0.3]                                   % alpha is proportional to the steepness squared
    h = plot(ax, gamma, alpha .* (s./steepness).^2, ':', 'Color', gray, 'DisplayName', 'steepness k_0H_s/2');
    if s > 0.1, h.HandleVisibility = 'off'; end
    text(ax, 7.05, alpha(end) * (s/steepness(end))^2, sprintf('%.1f', s), 'Color', gray, 'FontSize', 8);
end
if ~isempty(scatter_file)
    data  = struct2cell(load(scatter_file));
    data  = data{find(cellfun(@istable, data), 1)};
    ratio = data.alpha ./ interp1(gamma, alpha, data.gamma, 'pchip');
    plot(ax, data.gamma, data.alpha, '+', 'Color', blue(2,:), 'MarkerSize', 5, 'DisplayName', 'North Atlantic scatter diagram');
    fprintf('[StabilityDiagrams] Scatter diagram: %d of %d sea states unstable, total likelihood %.2g%%\n', ...
        nnz(ratio > 1), height(data), 100*sum(data.p(ratio > 1))/sum(data.p));
end
text(ax, 5.2, 0.08, 'unstable', 'Color', ink);
text(ax, 1.6, 0.006, 'stable', 'Color', ink);
xlim(ax, [0.8 7.4]);
ylim(ax, [3e-3 0.3]);
finish(f, ax, '\gamma (peakedness)', '\alpha (intensity)', 'JONSWAP spectra', fullfile(out, 'jonswap_gamma_alpha.png'));

%% The same in physical units: Hs = 2*steepness/k0, k0 = (2 pi/Tp)^2/g
[f, ax] = newFigure();
Tp = linspace(4, 20, 200);
k0 = (2*pi./Tp).^2 / 9.81;
G  = [1 2 3.3 5];
for i = 1:4
    s = interp1(gamma, steepness, G(i), 'pchip');
    plot(ax, Tp, 2*s./k0, '-', 'Color', blue(i,:), 'LineWidth', 1.5, 'DisplayName', sprintf('\\gamma = %.3g', G(i)));
    t = min(19.6, sqrt(17.5 * (2*pi)^2 / (2*s*9.81)));
    text(ax, t, 18.6, sprintf('%.3g', G(i)), 'Color', ink, 'HorizontalAlignment', 'center', 'FontSize', 9);
end
text(ax, 17.6, 2, 'stable', 'Color', ink);
text(ax, 5, 16, 'unstable', 'Color', ink);
ylim(ax, [0 19.5]);
finish(f, ax, 'peak period T_p (s)', 'significant wave height H_s (m)', 'JONSWAP spectra: threshold for each \gamma', ...
    fullfile(out, 'jonswap_Tp_Hs.png'));

%% Gaussian spectra: exact threshold, k0*Hs/2 = width/sqrt(2), and computed points
[f, ax] = newFigure();
w = linspace(0, 0.3, 50);
plot(ax, w, w/sqrt(2), '-', 'Color', ink, 'LineWidth', 1.8, 'DisplayName', 'exact threshold');
W = 0.05:0.05:0.3;
c = zeros(size(W));
for i = 1:numel(W)
    [~, ~, ratio] = CheckPenroseCondition(gaussian_spectrum('steepness', 0.1, 'width', W(i), 'k0', 1).S, ...
        1/(8*pi), false, 1e-3, 5);
    c(i) = 0.1 / sqrt(ratio);
end
plot(ax, W, c, 'o', 'MarkerFaceColor', blue(2,:), 'MarkerEdgeColor', 'w', 'MarkerSize', 7, 'DisplayName', 'computed');
text(ax, 0.05, 0.16, 'unstable', 'Color', ink);
text(ax, 0.22, 0.06, 'stable', 'Color', ink);
finish(f, ax, 'width of the spectrum, relative to k_0', 'steepness k_0H_s/2', 'Gaussian spectra', ...
    fullfile(out, 'gaussian_width.png'));

end


function alpha = critical(gamma)
% The most unstable disturbances of these spectra are the longest ones.
[~, ~, ratio] = CheckPenroseCondition(jonswap('alpha', 1, 'gamma', gamma, 'k0', 1).S, 1/(8*pi), false, 1e-3, 5);
alpha = 1 / ratio;
end

function [f, ax] = newFigure()
f  = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [3 3 15 10.5]);
ax = axes(f, 'FontSize', 10, 'XColor', [0.3 0.3 0.3], 'YColor', [0.3 0.3 0.3], 'NextPlot', 'add');
grid(ax, 'on');
end

function finish(f, ax, x_label, y_label, title_text, file)
ax.YMinorGrid = 'off';
xlabel(ax, x_label);
ylabel(ax, y_label);
title(ax, title_text, 'FontWeight', 'normal');
legend(ax, 'Location', 'southoutside', 'NumColumns', 2, 'Box', 'off', 'FontSize', 8);
exportgraphics(f, file, 'Resolution', 150);
close(f);
end
