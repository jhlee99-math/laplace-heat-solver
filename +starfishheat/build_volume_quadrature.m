function volumeQuad = build_volume_quadrature(boundary, volumeCfg, fieldHandle)
%BUILD_VOLUME_QUADRATURE  Midpoint rule for the volume potential of u0.
%
%   Cell centres of a grid_size x grid_size grid over the bounding box of
%   Omega become sources with strength = cell area * u0(centre).
%
%   volumeCfg.support = 'box'      keep every cell where |u0| is not
%                                  negligible, inside Omega or not. Any
%                                  smooth extension of u0 gives a valid
%                                  particular solution inside Omega, and
%                                  avoiding the jump at the boundary keeps
%                                  the midpoint rule accurate there.
%                     = 'interior' keep only cells inside Omega.

domainMin = min(boundary);
domainMax = max(boundary);

xEdges = linspace(domainMin(1), domainMax(1), volumeCfg.grid_size + 1);
yEdges = linspace(domainMin(2), domainMax(2), volumeCfg.grid_size + 1);
cellWidth = [xEdges(2) - xEdges(1), yEdges(2) - yEdges(1)];

xCenters = 0.5*(xEdges(1:end-1) + xEdges(2:end));
yCenters = 0.5*(yEdges(1:end-1) + yEdges(2:end));
[gridX, gridY] = meshgrid(xCenters, yCenters);
allValues = starfishheat.evaluate_field(fieldHandle, [gridX(:).'; gridY(:).']);

switch lower(volumeCfg.support)
    case 'box'
        keep = abs(allValues) > volumeCfg.drop_tolerance * max(abs(allValues));
    case 'interior'
        isInterior = logical(chunkerinterior(boundary, {xCenters, yCenters}));
        keep = isInterior(:);
    otherwise
        error('Unknown volume support "%s".', volumeCfg.support);
end

volumeQuad = struct();
volumeQuad.sources       = [gridX(keep).'; gridY(keep).'];
volumeQuad.source_values = allValues(keep);
volumeQuad.weights       = prod(cellWidth) * ones(nnz(keep), 1);
volumeQuad.strengths     = volumeQuad.weights .* volumeQuad.source_values;
volumeQuad.cell_width    = sqrt(prod(cellWidth));

volumeQuad.has_precomputed_distances = false;
volumeQuad.boundary_distances = [];
volumeQuad.boundary_cosines   = [];
volumeQuad.target_distances   = [];
end
