function cfg = apply_speed_preset(cfg)
%APPLY_SPEED_PRESET  Overwrite resolution settings according to cfg.speed_preset.
%
%   preset      chunker nover   plot grid   volume grid   Talbot nodes (small/mid/large t)
%   ---------   -------------   ---------   -----------   --------------------------------
%   fast        0               90          80            32 / 24 / 20
%   balanced    1               120         110           48 / 32 / 24
%   accurate    2               150         140           64 / 48 / 32
%
%   Talbot accuracy saturates near 1e-10 well below these counts (more nodes
%   only amplify rounding error), so the presets mostly trade spatial
%   resolution. An older 'fast' preset used the hybrid Bromwich contour,
%   which was 12-31% off for t > 0.05; all presets now use Talbot.

switch lower(cfg.speed_preset)
    case 'fast'
        cfg = set_resolution(cfg, 0, 90, 80);
        cfg = set_talbot_node_counts(cfg, 32, 24, 20);

    case 'balanced'
        cfg = set_resolution(cfg, 1, 120, 110);
        cfg = set_talbot_node_counts(cfg, 48, 32, 24);

    case 'accurate'
        cfg = set_resolution(cfg, 2, 150, 140);
        cfg = set_talbot_node_counts(cfg, 64, 48, 32);

    otherwise
        error('Unknown speed preset "%s".', cfg.speed_preset);
end
end


function cfg = set_resolution(cfg, nover, plotGrid, volumeGrid)
cfg.boundary.chunker_params.nover = nover;
cfg.plot.grid_size                = plotGrid;
cfg.volume.grid_size              = volumeGrid;
end


function cfg = set_talbot_node_counts(cfg, numSmallT, numMidT, numLargeT)
cfg.contour.talbot.use_time_adaptive_nodes = true;
cfg.contour.talbot.num_nodes_small_t       = numSmallT;
cfg.contour.talbot.num_nodes_mid_t         = numMidT;
cfg.contour.talbot.num_nodes_large_t       = numLargeT;
end
