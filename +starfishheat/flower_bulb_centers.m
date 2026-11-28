function [centers, radii] = flower_bulb_centers(geo)
%FLOWER_BULB_CENTERS  2 x numBulbs bulb centres and their radii.
%
%   geo.bulb_radius may be a scalar or one radius per bulb (unequal bulbs
%   break the symmetry and decide where the heat eventually settles).

angles  = geo.angle_offset + 2*pi*(0:geo.num_bulbs-1) / geo.num_bulbs;
centers = geo.bulb_distance * [cos(angles); sin(angles)];

radii = geo.bulb_radius(:).';
if isscalar(radii)
    radii = repmat(radii, 1, geo.num_bulbs);
end
end
