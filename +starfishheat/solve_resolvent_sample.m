function sample = solve_resolvent_sample(boundary, volumeQuad, s, targetPoints, solverOpts)
%SOLVE_RESOLVENT_SAMPLE  Solve (s - Laplacian) U = u0 in Omega with Dirichlet or Neumann data.
%
%   U = V + W, with kappa = sqrt(s) and Helmholtz wavenumber k = i*kappa:
%     V = Yukawa volume potential of u0 (particular solution).
%     W fixes the boundary condition:
%       dirichlet (U = 0):     W = D sigma,  (-1/2 I + D) sigma = -V      on the boundary
%       neumann   (dU/dn = 0): W = S sigma,  (+1/2 I + S') sigma = -dV/dn on the boundary
%   Both are second-kind equations (normals point outward).
%
%   solverOpts.boundary_condition  'dirichlet' | 'neumann'
%   solverOpts.block_size          block size for the volume sums

kappa = starfishheat.principal_sqrt(s);
helmholtzWavenumber = 1i * kappa;
eyeMatrix = eye(boundary.npt);

switch lower(solverOpts.boundary_condition)
    case 'dirichlet'
        layerKernel  = kernel('helmholtz', 'd', helmholtzWavenumber);
        boundaryOperator = -0.5*eyeMatrix + chunkermat(boundary, layerKernel);
        boundaryData = -volume_potential(volumeQuad, boundary.r(:,:), [], ...
            volumeQuad.boundary_distances, [], kappa, solverOpts.block_size);

    case 'neumann'
        layerKernel  = kernel('helmholtz', 's', helmholtzWavenumber);
        boundaryOperator = 0.5*eyeMatrix + ...
            chunkermat(boundary, kernel('helmholtz', 'sprime', helmholtzWavenumber));
        boundaryData = -volume_potential(volumeQuad, boundary.r(:,:), boundary.n(:,:), ...
            volumeQuad.boundary_distances, volumeQuad.boundary_cosines, kappa, solverOpts.block_size);

    otherwise
        error('Unknown boundary condition "%s".', solverOpts.boundary_condition);
end

density = boundaryOperator \ boundaryData;
residual = norm(boundaryOperator*density - boundaryData) / max(1, norm(boundaryData));

layerAtTargets = chunkerkerneval(boundary, layerKernel, density, targetPoints);
volumeAtTargets = volume_potential(volumeQuad, targetPoints, [], ...
    volumeQuad.target_distances, [], kappa, solverOpts.block_size);

sample = struct();
sample.s     = s;
sample.kappa = kappa;
sample.solution_at_targets   = volumeAtTargets + layerAtTargets(:);
sample.linear_solve_relres   = residual;
sample.boundary_trace_relres = residual;   % kept for cache-schema compatibility
end


function values = volume_potential(volumeQuad, points, normals, cachedDistances, cachedCosines, kappa, blockSize)
% V (normals empty) or dV/dn at points, from cached geometry when it matches.
wantNormalDerivative = ~isempty(normals);
useCache = volumeQuad.has_precomputed_distances && ...
    size(cachedDistances, 1) == size(points, 2) && ...
    (~wantNormalDerivative || ~isempty(cachedCosines));

if useCache
    if ~wantNormalDerivative
        cachedCosines = [];
    end
    values = starfishheat.evaluate_yukawa_from_distances( ...
        cachedDistances, volumeQuad.strengths, kappa, blockSize, cachedCosines);
else
    values = starfishheat.evaluate_yukawa_direct(points, volumeQuad, kappa, blockSize, normals);
end
end
