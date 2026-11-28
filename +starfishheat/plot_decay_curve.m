function figureHandle = plot_decay_curve(results)
%PLOT_DECAY_CURVE  Long-time behaviour of u.
%
%   dirichlet: max_x |u(t,x)| on a log scale; it ends on a straight line
%              with slope -lambda_1.
%   neumann:   max u and min u squeezing onto the conserved mean
%              (integral of u0) / |Omega|.

style = starfishheat.plot_style();
t = results.times;

figureHandle = figure('Name', 'Decay check', 'Color', style.surface);

if strcmpi(results.cfg.problem.boundary_condition, 'neumann')
    meanValue = starfishheat.conserved_mean(results);
    maxCurve = max(results.solution, [], 1);
    minCurve = min(results.solution, [], 1);

    semilogx(t, maxCurve, '-o', 'Color', style.hot, 'LineWidth', 1.8, ...
        'MarkerSize', 4, 'MarkerFaceColor', style.hot);
    hold on
    semilogx(t, minCurve, '-o', 'Color', style.cold, 'LineWidth', 1.8, ...
        'MarkerSize', 4, 'MarkerFaceColor', style.cold);
    yline(meanValue, '--', 'Color', style.muted, 'LineWidth', 1.2);
    legend({'max u (hot spot)', 'min u (cold spot)', 'conserved mean'}, ...
        'Location', 'northeast', 'Box', 'off');
    ylabel('u');
    title('Approach to equilibrium (insulated boundary)');
else
    maxAbs = max(abs(results.solution), [], 1);
    lineHandle = semilogy(t, maxAbs, '-o', 'Color', style.series(1, :), ...
        'LineWidth', 1.8, 'MarkerSize', 6);
    lineHandle.MarkerFaceColor = lineHandle.Color;
    ylabel('max_{x \in \Omega} |u(t,x)|');
    title('Large-time decay (u = 0 on the boundary)');
end

grid on
box off
xlabel('t');
end
