function [distanceMatrix, normalCosines] = pairwise_distance_matrix( ...
    targetPoints, sourcePoints, blockSize, cellWidth, targetNormals)
%PAIRWISE_DISTANCE_MATRIX  Target-source distances, singularity-safe, in blocks.
%
%   [D, C] = pairwise_distance_matrix(targets, sources, blockSize, cellWidth, normals)
%
%   D(i,j) = |x_i - y_j|, clamped below at the self-cell radius
%   r_cell = 0.346 * cellWidth: the radius whose log equals the mean of
%   log|x| over a cell, so a target sitting on a source sees the cell
%   average of the log-singular kernel instead of K0(kappa*eps).
%
%   C(i,j) = n_i . (x_i - y_j) / |x_i - y_j|  (only if normals are given;
%   0 when the points coincide, where the cell-averaged gradient vanishes).

if nargin < 4 || isempty(cellWidth)
    cellWidth = 0;
end
wantCosines = nargin >= 5 && ~isempty(targetNormals);

meanLogUnitCell = (log(0.5) - 3 + pi/2) / 2;
minDistance = max(cellWidth * exp(meanLogUnitCell), eps);

numTargets = size(targetPoints, 2);
distanceMatrix = zeros(numTargets, size(sourcePoints, 2));
normalCosines  = [];
if wantCosines
    normalCosines = zeros(size(distanceMatrix));
end

for firstTarget = 1:blockSize:numTargets
    batch = firstTarget:min(numTargets, firstTarget + blockSize - 1);

    dx = targetPoints(1, batch).' - sourcePoints(1,:);
    dy = targetPoints(2, batch).' - sourcePoints(2,:);
    r  = hypot(dx, dy);

    if wantCosines
        cosines = (targetNormals(1, batch).' .* dx + targetNormals(2, batch).' .* dy) ./ r;
        cosines(r == 0) = 0;
        normalCosines(batch, :) = cosines;   %#ok<AGROW> preallocated above when wanted
    end

    distanceMatrix(batch, :) = max(r, minDistance);
end
end
