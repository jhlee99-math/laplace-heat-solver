function figureHandle = plot_metastability(results)
%PLOT_METASTABILITY  Where the heat is, and where the hottest point goes.
%
%   Left:  hot-spot trajectory (argmax of u at every output time) drawn over
%          the late-time field u - mean. It ends on the boundary, at the far
%          tip of the starting bulb, the behaviour the hot spots conjecture
%          predicts for the slowest Neumann mode.
%   Right: share of the total heat held by the starting bulb, by one of the
%          other bulbs (their average) and by the core + necks. A plateau
%          means the heat is trapped; the dashed lines are the equilibrium
%          shares (area fractions).

style  = starfishheat.plot_style();
t      = results.times;
u      = results.solution;
[labels, numBulbs] = starfishheat.flower_regions(results);

startBulb = find_start_bulb(results, labels);
others    = setdiff(1:numBulbs, startBulb);

figureHandle = figure('Name', 'Metastability', 'Color', style.surface, 'Position', [100 100 1100 440]);
layout = tiledlayout(1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

% --- Hot-spot trajectory ---------------------------------------------------
nexttile
lateField = u(:, end) - mean(u(:, end));
starfishheat.draw_field(results, lateField, diverging_map(), 1.1);
clim([-1 1] * max(abs(lateField)));

[~, hotIndex] = max(u, [], 1);
path = results.targets(:, hotIndex);
plot(path(1, :), path(2, :), '-', 'Color', style.ink, 'LineWidth', 1.4);
timeFraction = (log(t) - log(t(1))) / max(log(t(end)) - log(t(1)), eps);
dotColors = interp1([0 1], [0.78 0.78 0.76; style.ink], timeFraction(:));
scatter(path(1, :), path(2, :), 30, dotColors, 'filled', 'MarkerEdgeColor', style.ink, 'LineWidth', 0.4);
plot(path(1, 1), path(2, 1), 's', 'MarkerSize', 9, 'MarkerFaceColor', style.surface, ...
    'MarkerEdgeColor', style.ink, 'LineWidth', 1.2);
plot(path(1, end), path(2, end), 'p', 'MarkerSize', 14, 'MarkerFaceColor', style.hot, ...
    'MarkerEdgeColor', style.ink);
title({'Hot-spot path (square = start, star = final)', 'background: late-time u - mean'});

% --- Heat shares -------------------------------------------------------------
nexttile
total      = sum(u, 1);
shareStart = sum(u(labels == startBulb, :), 1) ./ total;
shareOther = zeros(size(t));
for k = others
    shareOther = shareOther + sum(u(labels == k, :), 1) ./ total;
end
shareOther = shareOther / numel(others);
shareCore  = sum(u(labels == 0, :), 1) ./ total;

numPoints = numel(labels);
equilibrium = [nnz(labels == startBulb), mean(arrayfun(@(k) nnz(labels == k), others)), ...
    nnz(labels == 0)] / numPoints;

colors = style.series;
semilogx(t, shareStart, '-', 'Color', colors(1, :), 'LineWidth', 2.2); hold on
semilogx(t, shareOther, '-', 'Color', colors(2, :), 'LineWidth', 2.2);
semilogx(t, shareCore,  '-', 'Color', colors(3, :), 'LineWidth', 2.2);
for k = 1:3
    yline(equilibrium(k), '--', 'Color', colors(k, :), 'LineWidth', 1, 'HandleVisibility', 'off');
end
grid on
box off
ylim([0 1]);
xlim([t(1) t(end)]);
xlabel('t');
ylabel('share of total heat');
legend({'starting bulb', 'each other bulb (avg)', 'core + necks'}, 'Location', 'northeast', 'Box', 'off');
title('Heat trapped in one bulb, then shared');

title(layout, 'Metastability on the insulated flower');
end


function startBulb = find_start_bulb(results, labels)
[~, hottest] = max(results.initial_values);
startBulb = labels(hottest);
if startBulb == 0
    startBulb = 1;
end
end


function map = diverging_map()
% green (cold) -> light gray -> orange (hot)
anchors = [27 175 122; 240 239 236; 235 104 52] / 255;
map = interp1([0 0.5 1], anchors, linspace(0, 1, 256));
end
