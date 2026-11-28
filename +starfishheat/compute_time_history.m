function [solutionAtTimes, contourLog, resolventCache] = compute_time_history( ...
    boundary, volumeQuad, targetPoints, timeList, cfg, resolventCache)
%COMPUTE_TIME_HISTORY  Evaluate u(t, targets) by contour quadrature.
%
%   Contour selection depends on cfg.contour.mode. Every contour uses the
%   same resolvent cache and may serve one or more entries of timeList.
%   Output columns and log entries follow the input order of timeList.

solverOpts = struct( ...
    'boundary_condition', cfg.problem.boundary_condition, ...
    'block_size', cfg.volume.block_size);
contourCfg = cfg.contour;
numTimes = numel(timeList);
solutionAtTimes = zeros(size(targetPoints, 2), numTimes);
contourLog = repmat(make_log_entry('', NaN, NaN, NaN, NaN, 0, 0), 1, numTimes);

switch lower(contourCfg.mode)
    case 'talbot_windowed'
        ratio = contourCfg.talbot.window_ratio;
        remaining = true(1, numTimes);
        while any(remaining)
            windowMax = max(timeList(remaining));
            windowMin = windowMax / ratio;
            timeIndices = find(remaining & timeList >= windowMin);

            [nodes, weights, info] = starfishheat.build_talbot_contour( ...
                windowMax, contourCfg.talbot);
            info.method = 'talbot_windowed';
            [samples, newSolves] = fetch_samples(nodes);
            cachedNodeCount = numel(resolventCache.s_values);

            fprintf('window [%7.4f, %7.4f]: %2d times, N=%3d, new solves=%3d, total=%4d\n', ...
                windowMin, windowMax, numel(timeIndices), info.num_nodes, newSolves, cachedNodeCount);

            for index = timeIndices
                record_time(index, nodes, weights, info, samples, ...
                    newSolves * (timeList(index) == windowMax), false);
            end
            remaining(timeIndices) = false;
        end

    case 'bromwich'
        bromwich = contourCfg.shared_bromwich;
        [nodes, weights, info] = starfishheat.build_bromwich_contour( ...
            bromwich.gamma, bromwich.width, bromwich.num_nodes);
        [samples, newSolves] = fetch_samples(nodes);
        fprintf('Shared Bromwich contour: N=%d, W=%.3g, dw=%.3g, new solves=%d\n', ...
            info.num_nodes, info.width, info.domega, newSolves);

        for index = 1:numTimes
            record_time(index, nodes, weights, info, samples, newSolves, false);
        end

    case 'hybrid'
        timeCutoff = contourCfg.hybrid.time_cutoff;
        firstLargeIndex = find(timeList > timeCutoff, 1);
        if ~isempty(firstLargeIndex)
            bromwich = contourCfg.hybrid.shared_bromwich;
            [sharedNodes, sharedWeights, sharedInfo] = starfishheat.build_bromwich_contour( ...
                bromwich.gamma, bromwich.width, bromwich.num_nodes);
            sharedInfo.method = 'hybrid_bromwich';
            [sharedSamples, sharedNewSolves] = fetch_samples(sharedNodes);
            fprintf('Hybrid shared Bromwich (t > %.3g): N=%d, W=%.3g, dw=%.3g, new solves=%d\n', ...
                timeCutoff, sharedInfo.num_nodes, sharedInfo.width, sharedInfo.domega, sharedNewSolves);
        end

        talbotCfg = contourCfg;
        talbotCfg.mode = 'talbot';
        for index = 1:numTimes
            if timeList(index) > timeCutoff
                record_time(index, sharedNodes, sharedWeights, sharedInfo, sharedSamples, ...
                    sharedNewSolves * (index == firstLargeIndex), true);
            else
                solve_one_time(index, talbotCfg);
            end
        end

    otherwise
        for index = 1:numTimes
            solve_one_time(index, contourCfg);
        end
end

    function solve_one_time(index, timeContourCfg)
        [timeNodes, timeWeights, timeInfo] = ...
            starfishheat.build_contour_for_time(timeContourCfg, timeList(index));
        [timeSamples, timeNewSolves] = fetch_samples(timeNodes);
        record_time(index, timeNodes, timeWeights, timeInfo, timeSamples, timeNewSolves, true);
    end

    function [samples, newSolves] = fetch_samples(nodes)
        [samples, resolventCache, newSolves] = starfishheat.fetch_resolvent_samples( ...
            nodes, resolventCache, boundary, volumeQuad, targetPoints, solverOpts);
    end

    function record_time(index, nodes, weights, info, samples, newSolves, report)
        t = timeList(index);
        totalSolves = numel(resolventCache.s_values);
        solutionAtTimes(:, index) = starfishheat.invert_laplace_samples(samples, nodes, weights, t);
        contourLog(index) = make_log_entry(info.method, t, info.num_nodes, info.width, ...
            info.domega, newSolves, totalSolves);
        if report
            fprintf('t=%7.4f : %-18s N=%4d, W=%9.3g, dw=%9.3g, new=%4d, total=%4d\n', ...
                t, info.method, info.num_nodes, info.width, info.domega, newSolves, totalSolves);
        end
    end
end


function entry = make_log_entry(method, t, numNodes, width, domega, newSolves, totalSolves)
entry = struct('method', method, 'time', t, 'num_nodes', numNodes, 'width', width, ...
    'domega', domega, 'new_solves', newSolves, 'total_solves', totalSolves);
end
