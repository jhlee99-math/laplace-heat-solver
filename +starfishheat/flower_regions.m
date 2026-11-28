function [labels, numBulbs] = flower_regions(results)
%FLOWER_REGIONS  Label each target: k = inside bulb k, 0 = core or necks.

geo = results.cfg.geometry.flower;
[centers, radii] = starfishheat.flower_bulb_centers(geo);
numBulbs = size(centers, 2);

labels = zeros(1, size(results.targets, 2));
for k = 1:numBulbs
    insideBulb = vecnorm(results.targets - centers(:, k)) < radii(k) + geo.fillet;
    labels(insideBulb) = k;
end
end
