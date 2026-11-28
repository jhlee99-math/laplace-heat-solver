function [laplaceNodes, quadratureWeights, contourInfo] = ...
    build_bromwich_contour(gamma, width, numNodes)
%BUILD_BROMWICH_CONTOUR  Truncated vertical line  s = gamma + i*omega,  |omega| <= width.
%
%   Trapezoidal weights, scaled by 1/(2*pi) so that
%   u(t) ~ real( sum_k w_k * exp(s_k t) * U(s_k) ).

if numNodes < 2
    error('Bromwich contour needs at least two nodes.');
end

omega = linspace(-width, width, numNodes).';
domega = omega(2) - omega(1);

laplaceNodes = gamma + 1i*omega;

quadratureWeights = (domega / (2*pi)) * ones(numNodes, 1);
quadratureWeights(1) = 0.5 * quadratureWeights(1);
quadratureWeights(end) = 0.5 * quadratureWeights(end);

contourInfo = struct( ...
    'method', 'bromwich', ...
    'num_nodes', numNodes, ...
    'width', width, ...
    'domega', domega);
end
