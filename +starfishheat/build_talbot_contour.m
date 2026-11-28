function [laplaceNodes, quadratureWeights, contourInfo] = build_talbot_contour(t, talbotCfg)
%BUILD_TALBOT_CONTOUR  Optimised Talbot contour for time t.
%
%   s(theta) = shift + (N/t) * (a*theta*cot(b*theta) - c0 + i*d*theta),
%   theta in (-pi, pi), midpoint rule with N nodes. The parameters
%   (a, b, c0, d) are the Weideman-Trefethen optimal values.

if t <= 0
    error('t must be positive for inverse Laplace evaluation.');
end

numNodes = starfishheat.select_talbot_node_count(t, talbotCfg);
if numNodes < 8
    error('Talbot contour needs at least eight nodes.');
end

dtheta = 2*pi / numNodes;
theta = -pi + ((1:numNodes) - 0.5) * dtheta;

a = 0.5017;
b = 0.6407;
c0 = 0.6122;
d = 0.2645;

[shapeValues, shapeDerivatives] = starfishheat.talbot_shape(theta, a, b, c0, d);

laplaceNodes = talbotCfg.shift + (numNodes / t) * shapeValues(:);
ds_dtheta = (numNodes / t) * shapeDerivatives(:);
quadratureWeights = (dtheta / (2*pi*1i)) * ds_dtheta;

contourInfo = struct( ...
    'method', 'talbot', ...
    'num_nodes', numNodes, ...
    'width', NaN, ...
    'domega', dtheta);
end
