function figures = plot_initial_and_time_slices(results)
%PLOT_INITIAL_AND_TIME_SLICES  Heat maps of u0 and of u(t, .) at the snapshot times.
%
%   Each slice has its own colour scale (for Neumann the late-time field is
%   nearly flat, for Dirichlet it is tiny), so the *shape* stays visible.
%   Orange marker = hot spot (max), green marker = cold spot (min).

style = starfishheat.plot_style();
cfg   = results.cfg;

% --- Initial condition ----------------------------------------------------
initialFigure = figure('Name', 'Initial condition', 'Color', style.surface);
starfishheat.draw_field(results, results.initial_values, style.colormap, 1.4);
colorbar
title('Initial condition  u_0(x)');

% --- Snapshots ------------------------------------------------------------
snapshotTimes = cfg.plot.snapshot_times;
if isempty(snapshotTimes)
    snapshotTimes = results.times;
end
[~, snapshotIndices] = min(abs(results.times(:) - snapshotTimes(:).'), [], 1);

numSnapshots = numel(snapshotIndices);
numCols = ceil(sqrt(numSnapshots));
numRows = ceil(numSnapshots / numCols);

snapshotFigure = figure('Name', 'Heat solution', 'Color', style.surface, ...
    'Position', [100 100 330*numCols 300*numRows]);
layout = tiledlayout(numRows, numCols, 'Padding', 'compact', 'TileSpacing', 'compact');

for timeIndex = snapshotIndices
    nexttile
    values = results.solution(:, timeIndex);
    starfishheat.draw_field(results, values, style.colormap, 1.1);
    mark_extremes(results, values, style, strcmpi(cfg.problem.boundary_condition, 'neumann'));
    colorbar
    title(sprintf('t = %.3g', results.times(timeIndex)));
end

title(layout, sprintf('Heat solution (%s boundary), each panel on its own scale', ...
    cfg.problem.boundary_condition));
figures = [initialFigure, snapshotFigure];
end


function mark_extremes(results, values, style, showColdSpot)
[~, hot] = max(values);
plot(results.targets(1, hot), results.targets(2, hot), 'o', 'MarkerSize', 7, ...
    'MarkerFaceColor', style.hot, 'MarkerEdgeColor', style.surface, 'LineWidth', 1.2);
% Before heat has reached everywhere, min u is ~0 on a whole region and its
% location is meaningless, so the cold spot is shown only once u > 0 everywhere.
[minValue, cold] = min(values);
if showColdSpot && minValue > 1e-6 * max(values)
    plot(results.targets(1, cold), results.targets(2, cold), 'o', 'MarkerSize', 7, ...
        'MarkerFaceColor', style.cold, 'MarkerEdgeColor', style.surface, 'LineWidth', 1.2);
end
end
