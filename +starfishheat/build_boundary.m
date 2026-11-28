function boundary = build_boundary(cfg)
%BUILD_BOUNDARY  chunkie boundary for cfg.geometry.type ('starfish' | 'flower').

switch lower(cfg.geometry.type)
    case 'starfish'
        boundary = starfishheat.build_starfish_boundary(cfg);
    case 'flower'
        boundary = starfishheat.build_flower_boundary(cfg);
    otherwise
        error('Unknown geometry type "%s".', cfg.geometry.type);
end
end
