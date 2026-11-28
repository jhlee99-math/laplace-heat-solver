function values = evaluate_yukawa_direct(targetPoints, volumeQuad, kappa, blockSize, targetNormals)
%EVALUATE_YUKAWA_DIRECT  Volume potential (or dV/dn) with geometry computed on the fly.
%
%   Same kernels as evaluate_yukawa_from_distances; targets are processed in
%   blocks of blockSize so memory stays bounded. Pass targetNormals to get
%   the normal derivative instead of the potential.

wantNormalDerivative = nargin >= 5 && ~isempty(targetNormals);
numTargets = size(targetPoints, 2);
values = zeros(numTargets, 1);
if numTargets == 0 || isempty(volumeQuad.sources)
    return;
end

for firstTarget = 1:blockSize:numTargets
    batch = firstTarget:min(numTargets, firstTarget + blockSize - 1);
    if wantNormalDerivative
        [r, cosines] = starfishheat.pairwise_distance_matrix(targetPoints(:, batch), ...
            volumeQuad.sources, numel(batch), volumeQuad.cell_width, targetNormals(:, batch));
    else
        r = starfishheat.pairwise_distance_matrix(targetPoints(:, batch), ...
            volumeQuad.sources, numel(batch), volumeQuad.cell_width);
        cosines = [];
    end
    values(batch) = starfishheat.evaluate_yukawa_from_distances( ...
        r, volumeQuad.strengths, kappa, numel(batch), cosines);
end
end
