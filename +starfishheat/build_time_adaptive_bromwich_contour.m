function [laplaceNodes, quadratureWeights, contourInfo] = ...
    build_time_adaptive_bromwich_contour(t, adaptiveCfg)
%BUILD_TIME_ADAPTIVE_BROMWICH_CONTOUR  Bromwich line whose width scales like alpha/t.
%
%   Width is clamped to [min_width, max_width] and the node count is chosen
%   to keep the spacing near target_domega (capped at max_nodes, kept odd).

if t <= 0
    error('t must be positive for inverse Laplace evaluation.');
end

targetWidth = adaptiveCfg.alpha / t;
width = min(max(targetWidth, adaptiveCfg.min_width), adaptiveCfg.max_width);

numNodes = 2*ceil(width / adaptiveCfg.target_domega) + 1;

maxNodes = adaptiveCfg.max_nodes;
if mod(maxNodes, 2) == 0
    maxNodes = maxNodes - 1;
end

numNodes = min(numNodes, maxNodes);
numNodes = max(numNodes, 3);

[laplaceNodes, quadratureWeights, contourInfo] = ...
    starfishheat.build_bromwich_contour(adaptiveCfg.gamma, width, numNodes);

contourInfo.method = 'bromwich_tadaptive';
end
