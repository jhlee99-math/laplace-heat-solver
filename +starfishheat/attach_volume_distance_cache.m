function volumeQuad = attach_volume_distance_cache(volumeQuad, boundary, targetPoints, volumeCfg)
%ATTACH_VOLUME_DISTANCE_CACHE  Precompute source-target geometry for the volume potential.
%
%   Distances (and boundary normal cosines, needed for Neumann data) do not
%   depend on the Laplace node s, so computing them once saves a lot of
%   work when many resolvents are solved. Skipped when the estimated memory
%   exceeds volumeCfg.max_precompute_mb; the solver then computes them on
%   the fly.

volumeQuad.has_precomputed_distances = false;
volumeQuad.boundary_distances = [];
volumeQuad.boundary_cosines   = [];
volumeQuad.target_distances   = [];

if ~volumeCfg.precompute_distances
    return;
end

numSources       = size(volumeQuad.sources, 2);
numBoundaryNodes = boundary.npt;
numTargets       = size(targetPoints, 2);

estimatedMb = 8 * numSources * (2*numBoundaryNodes + numTargets) / (1024^2);
if estimatedMb > volumeCfg.max_precompute_mb
    fprintf('Skipping distance precompute (estimated %.1f MB > limit %.1f MB).\n', ...
        estimatedMb, volumeCfg.max_precompute_mb);
    return;
end

fprintf('Precomputing volume-potential geometry (%.1f MB) ...\n', estimatedMb);

[volumeQuad.boundary_distances, volumeQuad.boundary_cosines] = ...
    starfishheat.pairwise_distance_matrix(boundary.r(:,:), volumeQuad.sources, ...
        volumeCfg.precompute_block_size, volumeQuad.cell_width, boundary.n(:,:));

volumeQuad.target_distances = starfishheat.pairwise_distance_matrix( ...
    targetPoints, volumeQuad.sources, volumeCfg.precompute_block_size, volumeQuad.cell_width);

volumeQuad.has_precomputed_distances = true;
end
