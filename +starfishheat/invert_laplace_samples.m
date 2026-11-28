function valuesAtTime = invert_laplace_samples( ...
    resolventSamples, laplaceNodes, quadratureWeights, t)
%INVERT_LAPLACE_SAMPLES  Contour quadrature  u(t) = real( sum_k w_k exp(s_k t) U(s_k) ).

integrandWeights = quadratureWeights(:) .* exp(laplaceNodes(:) * t);
valuesAtTime = real(resolventSamples * integrandWeights);
end
