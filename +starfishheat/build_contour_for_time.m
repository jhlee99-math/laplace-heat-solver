function [laplaceNodes, quadratureWeights, contourInfo] = build_contour_for_time(contourCfg, t)
%BUILD_CONTOUR_FOR_TIME  Build the contour for a single time t from cfg.contour.mode.

switch lower(contourCfg.mode)
    case 'bromwich_tadaptive'
        [laplaceNodes, quadratureWeights, contourInfo] = ...
            starfishheat.build_time_adaptive_bromwich_contour(t, contourCfg.adaptive_bromwich);

    case 'talbot'
        [laplaceNodes, quadratureWeights, contourInfo] = ...
            starfishheat.build_talbot_contour(t, contourCfg.talbot);

    case 'bromwich'
        [laplaceNodes, quadratureWeights, contourInfo] = ...
            starfishheat.build_bromwich_contour( ...
                contourCfg.shared_bromwich.gamma, ...
                contourCfg.shared_bromwich.width, ...
                contourCfg.shared_bromwich.num_nodes);

    otherwise
        error('Unknown contour method "%s".', contourCfg.mode);
end
end
