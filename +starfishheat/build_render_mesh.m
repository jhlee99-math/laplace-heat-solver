function mesh = build_render_mesh(boundary, targets)
%BUILD_RENDER_MESH  Triangulation of targets + boundary nodes, clipped to Omega.
%
%   Plotting on the uniform grid leaves a staircase of empty cells along
%   the boundary. Adding the boundary nodes as vertices (valued by their
%   nearest interior target) and dropping triangles whose centroid lies
%   outside Omega gives heat maps that run exactly up to the curve.

boundaryPoints = boundary.r(:,:);
vertices = [targets, boundaryPoints];

faces = delaunay(vertices(1,:), vertices(2,:));
centroids = (vertices(:, faces(:,1)) + vertices(:, faces(:,2)) + vertices(:, faces(:,3))) / 3;
faces = faces(logical(chunkerinterior(boundary, centroids)), :);

% nearest interior target for every boundary node (blocked to bound memory)
numBoundary = size(boundaryPoints, 2);
nearestTarget = zeros(numBoundary, 1);
for first = 1:500:numBoundary
    batch = first:min(numBoundary, first + 499);
    d2 = (boundaryPoints(1, batch).' - targets(1,:)).^2 + (boundaryPoints(2, batch).' - targets(2,:)).^2;
    [~, nearestTarget(batch)] = min(d2, [], 2);
end

mesh = struct('vertices', vertices.', 'faces', faces, ...
    'num_targets', size(targets, 2), 'boundary_source', nearestTarget);
end
