function export_animation(results, file, varargin)
%EXPORT_ANIMATION  Write the heat flow as a looping GIF (used as the README hero).
%
%   results = run_starfish_heat;
%   starfishheat.export_animation(results, 'docs/figures/flower_neumann.gif')
%
%   Options (name-value):
%     'substeps'    frames drawn between consecutive output times (default 2;
%                   the field is interpolated linearly in log t)
%     'frame_delay' seconds per frame (default 0.07)
%     'size_px'     frame width and height in pixels (default 460)
%
%   Each frame is coloured on [0, max u(t)], so a field that has evened out
%   looks evenly coloured. The orange dot is the hot spot. For the flower the
%   share of heat still in the starting bulb is printed in the corner.

opts = struct('substeps', 2, 'frame_delay', 0.07, 'size_px', 460);
for k = 1:2:numel(varargin)
    opts.(varargin{k}) = varargin{k+1};
end

style  = starfishheat.plot_style();
% Drop near-duplicate output times (e.g. 30 from logspace and 30 from the
% snapshot list), which would break the interpolation below.
keep   = [true, diff(log(results.times(:).')) > 1e-9];
times  = [0, results.times(keep)];
fields = [results.initial_values(:), results.solution(:, keep)];
isFlower = strcmpi(results.cfg.geometry.type, 'flower');
if isFlower
    labels = starfishheat.flower_regions(results);
    [~, hottest] = max(results.initial_values);
    startBulb = max(labels(hottest), 1);
end

% Frame times: interpolate in log t between output times (t = 0 is shown once).
logT = log(times(2:end));
frameLogT = interp1(1:numel(logT), logT, linspace(1, numel(logT), (numel(logT) - 1) * opts.substeps + 1));
frameFields = [fields(:, 1), interp1(logT, fields(:, 2:end).', frameLogT).'];
frameTimes  = [0, exp(frameLogT)];

% Hold the first and the last frame a little longer.
holdCount = [8, ones(1, numel(frameTimes) - 2), 14];

figureHandle = figure('Color', style.surface, 'Visible', 'off', 'Units', 'pixels', ...
    'Position', [100 100 opts.size_px opts.size_px]);
axesHandle = axes(figureHandle, 'Position', [0.03 0.03 0.94 0.94]);

if ~isfolder(fileparts(file)) && ~isempty(fileparts(file))
    mkdir(fileparts(file));
end

for frame = 1:numel(frameTimes)
    cla(axesHandle);
    values = frameFields(:, frame);
    starfishheat.draw_field(results, values, style.colormap, 1.2);
    clim(axesHandle, [0, max(values)]);

    [~, hot] = max(values);
    plot(axesHandle, results.targets(1, hot), results.targets(2, hot), 'o', 'MarkerSize', 7, ...
        'MarkerFaceColor', style.hot, 'MarkerEdgeColor', style.surface, 'LineWidth', 1.2);

    text(axesHandle, 0.02, 0.98, sprintf('t = %s', format_time(frameTimes(frame))), ...
        'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 13, ...
        'FontWeight', 'bold', 'Color', style.ink);
    if isFlower
        share = sum(values(labels == startBulb)) / sum(values);
        text(axesHandle, 0.02, 0.91, {sprintf('%.0f%% of the heat', 100 * share), 'in the starting bulb'}, ...
            'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 10, 'Color', style.muted);
    end
    drawnow

    image = print(figureHandle, '-RGBImage', '-r0');
    [indexed, map] = rgb2ind(image, 256, 'nodither');
    delay = opts.frame_delay * holdCount(frame);
    if frame == 1
        imwrite(indexed, map, file, 'gif', 'LoopCount', Inf, 'DelayTime', delay);
    else
        imwrite(indexed, map, file, 'gif', 'WriteMode', 'append', 'DelayTime', delay);
    end
end
close(figureHandle);
fprintf('Exported %s (%d frames)\n', file, numel(frameTimes));
end


function label = format_time(t)
if t == 0
    label = '0';
elseif t < 0.1
    label = sprintf('%.3f', t);
elseif t < 10
    label = sprintf('%.2f', t);
else
    label = sprintf('%.1f', t);
end
end
