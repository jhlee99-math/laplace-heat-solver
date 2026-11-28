function [gridX, gridY, isInterior, interiorTargets] = ...
    build_interior_target_grid(boundary, gridSize, padding)
%BUILD_INTERIOR_TARGET_GRID  Uniform plotting grid and the subset of points inside Omega.
%
%   interiorTargets is 2 x M (one column per interior grid point).

domainMin = min(boundary);
domainMax = max(boundary);
domainExtent = domainMax - domainMin;

xGrid = linspace( ...
    domainMin(1) - padding*domainExtent(1), ...
    domainMax(1) + padding*domainExtent(1), ...
    gridSize);

yGrid = linspace( ...
    domainMin(2) - padding*domainExtent(2), ...
    domainMax(2) + padding*domainExtent(2), ...
    gridSize);

[gridX, gridY] = meshgrid(xGrid, yGrid);

isInterior = logical(chunkerinterior(boundary, {xGrid, yGrid}));
interiorTargets = [gridX(isInterior).'; gridY(isInterior).'];
end
