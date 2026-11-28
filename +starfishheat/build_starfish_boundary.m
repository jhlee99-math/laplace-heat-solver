function boundary = build_starfish_boundary(cfg)
%BUILD_STARFISH_BOUNDARY  chunkie discretisation of the starfish curve.
%
%   r(theta) = 1 + amplitude * cos(num_arms * (theta + angle_offset)).

shape = cfg.geometry.starfish;

radius = @(t) 1 + shape.amplitude*cos(shape.num_arms*(shape.angle_offset + t(:).'));
starfishCurve = @(t) [radius(t).*cos(t(:).'); radius(t).*sin(t(:).')];

boundary = chunkerfunc(starfishCurve, cfg.boundary.chunker_params);
end
