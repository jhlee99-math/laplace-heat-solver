function print_sanity_checks(results, resolventCache, contourLog)
%PRINT_SANITY_CHECKS  Short report: early-time error vs u0, decay or conservation, residuals.

t = results.times;
u = results.solution;
u0 = results.initial_values;
maxByTime = max(u, [], 1);

fprintf('\nSanity checks (%s boundary):\n', results.cfg.problem.boundary_condition);

relErr = norm(u(:, 1) - u0) / max(norm(u0), eps);
fprintf('  t = %.3g (smallest): rel-L2(u(t)-u0)       = %.3e\n', t(1), relErr);
fprintf('  max u at t = %.3g / %.3g             = %.3e / %.3e\n', t(1), t(end), maxByTime(1), maxByTime(end));
if numel(t) > 1
    fprintf('  max principle: max(diff(max u))           = %.3e  (should be <= 0)\n', max(diff(maxByTime)));
end

if strcmpi(results.cfg.problem.boundary_condition, 'neumann')
    [meanValue, totalHeat, area] = starfishheat.conserved_mean(results);
    gridMass = sum(u, 1) / sum(u0);
    fprintf('  |Omega| = %.5f, integral of u0 = %.5f, mean = %.5e\n', area, totalHeat, meanValue);
    fprintf('  grid heat ratio sum(u(t))/sum(u0) in       [%.4f, %.4f]\n', min(gridMass), max(gridMass));
    fprintf('  final mean of u vs conserved mean           = %.5e vs %.5e (rel %.2e)\n', ...
        mean(u(:, end)), meanValue, abs(mean(u(:, end)) - meanValue) / meanValue);
    fprintf('  final spread (max u - min u)/mean           = %.3e\n', ...
        (max(u(:, end)) - min(u(:, end))) / meanValue);
else
    fprintf('  decay ratio max u(t_end) / max u(t_start)  = %.3e\n', maxByTime(end) / max(maxByTime(1), eps));
end

if ~isempty(resolventCache.diagnostics)
    fprintf('  max resolvent linear-solve residual        = %.3e\n', ...
        max([resolventCache.diagnostics.linear_solve_relres]));
end
if ~isempty(contourLog)
    fprintf('  unique resolvent nodes in cache            = %d\n', max([contourLog.total_solves]));
end
end
