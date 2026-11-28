function [resolventSamples, resolventCache, numNewSolves] = fetch_resolvent_samples( ...
    laplaceNodes, resolventCache, boundary, volumeQuad, targetPoints, solverOpts)
%FETCH_RESOLVENT_SAMPLES  Resolvent values U(s_k) at the targets, using the cache.
%
%   u0 and the operator are real, so U(conj(s)) = conj(U(s)): only nodes with
%   Im(s) >= 0 are ever solved and stored; the mirror nodes are free.
%   Every node not found in resolventCache is solved and appended.
%   numNewSolves counts how many actual solves happened.

numNodes = numel(laplaceNodes);
resolventSamples = zeros(size(targetPoints, 2), numNodes);
numNewSolves = 0;

for nodeIndex = 1:numNodes
    s = laplaceNodes(nodeIndex);
    isMirrored = imag(s) < 0;
    if isMirrored
        s = conj(s);
    end

    cacheIndex = starfishheat.find_cached_resolvent_node(resolventCache.s_values, s);
    if cacheIndex == 0
        sample = starfishheat.solve_resolvent_sample(boundary, volumeQuad, s, targetPoints, solverOpts);

        resolventCache.s_values(end+1, 1)    = sample.s;
        resolventCache.target_values(:, end+1) = sample.solution_at_targets;
        resolventCache.diagnostics(end+1) = struct( ...
            's',                     sample.s, ...
            'kappa',                 sample.kappa, ...
            'linear_solve_relres',   sample.linear_solve_relres, ...
            'boundary_trace_relres', sample.boundary_trace_relres);

        cacheIndex = numel(resolventCache.s_values);
        numNewSolves = numNewSolves + 1;
    end

    values = resolventCache.target_values(:, cacheIndex);
    if isMirrored
        values = conj(values);
    end
    resolventSamples(:, nodeIndex) = values;
end
end
