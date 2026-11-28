function [meanValue, totalHeat, area] = conserved_mean(results)
%CONSERVED_MEAN  Equilibrium of the insulated problem: (integral of u0 over Omega) / |Omega|.
%
%   |Omega| = 1/2 * boundary integral of x . n   (exact up to chunkie accuracy)
%   integral of u0 = sum of volume-quadrature strengths at sources inside Omega

boundary = results.boundary;
area = 0.5 * sum(sum(boundary.r(:,:) .* boundary.n(:,:), 1) .* boundary.wts(:).');

volumeQuad = results.volume_quad;
inside = logical(chunkerinterior(boundary, volumeQuad.sources));
totalHeat = sum(volumeQuad.strengths(inside));

meanValue = totalHeat / area;
end
