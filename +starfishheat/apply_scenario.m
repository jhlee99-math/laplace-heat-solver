function cfg = apply_scenario(cfg)
%APPLY_SCENARIO  Geometry, boundary condition, initial data and times per scenario.
%
%   flower_neumann
%       Five bulbs hang off a small core on necks of width 0.08 and the
%       boundary is insulated (du/dn = 0), so heat is conserved. Heat placed
%       in the top bulb spreads over that bulb by t ~ 0.05 but ~90% of it is
%       still there at t ~ 0.3 (metastable); it then leaks into the core
%       (t ~ 1) and on to the other bulbs, reaching equal shares by t ~ 20.
%       Hot spots: from t ~ 0.3 on, the maximum sits on the boundary at the
%       far tip of the starting bulb and the minimum at the far tip of a
%       bottom bulb.
%
%   starfish_dirichlet
%       The original problem: u = 0 on a five-armed starfish. Heat just
%       collapses onto the first Dirichlet mode (lambda_2 - lambda_1 ~ 10).

switch lower(cfg.scenario)
    case 'flower_neumann'
        cfg.geometry.type = 'flower';
        cfg.problem.boundary_condition = 'neumann';

        centers = starfishheat.flower_bulb_centers(cfg.geometry.flower);
        cfg.initial.center    = centers(:, 1).';
        cfg.initial.sharpness = 30;

        cfg.plot.snapshot_times = [0.005, 0.05, 0.4, 2.0, 8.0, 30.0];
        cfg.time.eval_list = unique([logspace(log10(0.005), log10(30), 34), ...
                                     cfg.plot.snapshot_times]);

    case 'starfish_dirichlet'
        cfg.geometry.type = 'starfish';
        cfg.problem.boundary_condition = 'dirichlet';

        cfg.initial.center    = [0.20, -0.05];
        cfg.initial.sharpness = 18;

        cfg.plot.padding        = 0.25;
        cfg.time.eval_list      = [0.01, 0.03, 0.07, 0.15, 0.30, 0.60];
        cfg.plot.snapshot_times = cfg.time.eval_list;

    otherwise
        error('Unknown scenario "%s".', cfg.scenario);
end
end
