function results = run_starfish_heat(varargin)
%RUN_STARFISH_HEAT  Heat equation on a starfish / flower domain via Laplace inversion.
%
%   run_starfish_heat                                   % defaults from build_default_config
%   run_starfish_heat('scenario', 'starfish_dirichlet') % the original problem
%   run_starfish_heat('speed_preset', 'accurate', 'export_dir', 'docs/figures')
%   results = run_starfish_heat(...)                    % fields, grid, cfg for scripting
%
%   Problem
%       u_t = Laplacian(u) in Omega,  u(0) = u0,  and on the boundary either
%       u = 0 (dirichlet) or du/dn = 0 (neumann, insulated).
%
%   Method
%       1. Laplace transform in time turns each node s into a modified
%          Helmholtz (resolvent) problem  (s - Laplacian) U = u0.
%       2. Each resolvent is solved as  U = (Yukawa volume potential of u0)
%          + (layer potential fixing the boundary condition), with chunkie.
%       3. u(t,x) is recovered by Talbot quadrature; one contour serves a
%          whole window of output times. Solves are cached on disk.
%
%   Requires chunkie in ./chunkie (https://github.com/fastalgorithms/chunkie).

rootDir = fileparts(mfilename('fullpath'));
if isempty(rootDir)
    rootDir = pwd;
end
addpath(genpath(fullfile(rootDir, 'chunkie')));

options = parse_options(varargin{:});
cfg = starfishheat.build_default_config(rootDir, options);

[problem, volumeQuad] = prepare_problem(cfg);
[solutionAtTimes, contourLog, resolventCache] = solve_problem(problem, volumeQuad);
problem.solution = solutionAtTimes;
problem.volume_quad = volumeQuad;
results = present_results(problem, resolventCache, contourLog);
end


function [problem, volumeQuad] = prepare_problem(cfg)
fprintf('Scenario:                  %s (%s, %s preset)\n', ...
    cfg.scenario, cfg.problem.boundary_condition, cfg.speed_preset);

boundary = starfishheat.build_boundary(cfg);
fprintf('Boundary nodes:            %d\n', boundary.npt);

[gridX, gridY, isInterior, interiorTargets] = starfishheat.build_interior_target_grid( ...
    boundary, cfg.plot.grid_size, cfg.plot.padding);
fprintf('Interior target points:    %d\n', size(interiorTargets, 2));

initialField  = starfishheat.make_initial_field(cfg.initial);
initialValues = starfishheat.evaluate_field(initialField, interiorTargets);

volumeQuad = starfishheat.build_volume_quadrature(boundary, cfg.volume, initialField);
fprintf('Volume quadrature points:  %d\n', size(volumeQuad.sources, 2));

volumeQuad = starfishheat.attach_volume_distance_cache( ...
    volumeQuad, boundary, interiorTargets, cfg.volume);

problem = struct( ...
    'cfg', cfg, 'boundary', boundary, ...
    'grid_x', gridX, 'grid_y', gridY, 'is_interior', isInterior, ...
    'targets', interiorTargets, 'times', cfg.time.eval_list(:).', ...
    'initial_values', initialValues);
end


function [solutionAtTimes, contourLog, resolventCache] = solve_problem(problem, volumeQuad)
cfg = problem.cfg;
timeList = problem.times;
interiorTargets = problem.targets;
fprintf('Contour method:            %s, %d output times\n', cfg.contour.mode, numel(timeList));

resolventCache = starfishheat.init_resolvent_cache(size(interiorTargets, 2));
if cfg.cache.enabled
    [cacheHit, resolventCache] = starfishheat.load_resolvent_cache( ...
        cfg.cache.file, cfg.cache.id, interiorTargets);
    if cacheHit
        fprintf('Loaded resolvent cache: %s (%d nodes)\n', ...
            cfg.cache.file, numel(resolventCache.s_values));
    end
end

[solutionAtTimes, contourLog, resolventCache] = starfishheat.compute_time_history( ...
    problem.boundary, volumeQuad, interiorTargets, timeList, cfg, resolventCache);

if cfg.cache.enabled
    starfishheat.save_resolvent_cache( ...
        cfg.cache.file, cfg.cache.id, interiorTargets, resolventCache, cfg);
    fprintf('Saved resolvent cache: %s (%d nodes)\n', ...
        cfg.cache.file, numel(resolventCache.s_values));
end
end


function results = present_results(results, resolventCache, contourLog)
cfg = results.cfg;
results.render_mesh = starfishheat.build_render_mesh(results.boundary, results.targets);

figures = starfishheat.plot_initial_and_time_slices(results);
figures = [figures, starfishheat.plot_decay_curve(results)];
if strcmpi(cfg.geometry.type, 'flower')
    figures = [figures, starfishheat.plot_metastability(results)];
end

starfishheat.print_sanity_checks(results, resolventCache, contourLog);

if ~isempty(cfg.plot.export_dir)
    starfishheat.export_figures(figures, cfg.plot.export_dir, cfg.scenario);
end
end


function options = parse_options(varargin)
options = struct();
for k = 1:2:numel(varargin)
    options.(varargin{k}) = varargin{k+1};
end
end
