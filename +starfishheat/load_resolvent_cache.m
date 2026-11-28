function [cacheHit, resolventCache] = load_resolvent_cache(cacheFile, cacheId, targetPoints)
%LOAD_RESOLVENT_CACHE  Load a cache file if its id and target points match.
%
%   Reads both the current schema (cacheId / targetPoints / resolventCache)
%   and the legacy one (cache_id / targets / resdb).

cacheHit = false;
resolventCache = starfishheat.init_resolvent_cache(size(targetPoints, 2));

if ~isfile(cacheFile)
    return;
end

loaded = load(cacheFile);

[loadedCacheId, loadedTargets, loadedCache] = extract_cached_payload(loaded);
if isempty(loadedCacheId) || isempty(loadedTargets) || isempty(loadedCache)
    return;
end

if ~strcmp(loadedCacheId, cacheId)
    return;
end

if ~isequal(size(loadedTargets), size(targetPoints))
    return;
end

if max(abs(loadedTargets(:) - targetPoints(:))) > 1e-13
    return;
end

normalizedCache = normalize_cache_schema(loadedCache, size(targetPoints, 2));
if isempty(normalizedCache)
    return;
end

resolventCache = normalizedCache;
cacheHit = true;
end


function [cacheId, targetPoints, cacheStruct] = extract_cached_payload(loaded)
cacheId = [];
targetPoints = [];
cacheStruct = [];

if isfield(loaded, 'cacheId') && isfield(loaded, 'targetPoints') && isfield(loaded, 'resolventCache')
    cacheId = loaded.cacheId;
    targetPoints = loaded.targetPoints;
    cacheStruct = loaded.resolventCache;
    return;
end

if isfield(loaded, 'cache_id') && isfield(loaded, 'targets') && isfield(loaded, 'resdb')
    cacheId = loaded.cache_id;
    targetPoints = loaded.targets;
    cacheStruct = loaded.resdb;
end
end


function normalizedCache = normalize_cache_schema(cacheStruct, numTargets)
normalizedCache = [];

if ~isstruct(cacheStruct)
    return;
end

if isfield(cacheStruct, 's_values') && ...
        isfield(cacheStruct, 'target_values') && ...
        isfield(cacheStruct, 'diagnostics')

    if size(cacheStruct.target_values, 1) ~= numTargets
        return;
    end

    normalizedCache = cacheStruct;
    return;
end

if isfield(cacheStruct, 'slist') && ...
        isfield(cacheStruct, 'U') && ...
        isfield(cacheStruct, 'diag')

    if size(cacheStruct.U, 1) ~= numTargets
        return;
    end

    normalizedCache = struct();
    normalizedCache.s_values = cacheStruct.slist;
    normalizedCache.target_values = cacheStruct.U;
    normalizedCache.diagnostics = normalize_legacy_diagnostics(cacheStruct.diag);
end
end


function diagnostics = normalize_legacy_diagnostics(legacyDiagnostics)
diagnostics = struct( ...
    's', {}, ...
    'kappa', {}, ...
    'linear_solve_relres', {}, ...
    'boundary_trace_relres', {});

for k = 1:numel(legacyDiagnostics)
    diagnostics(k).s = legacyDiagnostics(k).s;
    diagnostics(k).kappa = legacyDiagnostics(k).kappa;
    diagnostics(k).linear_solve_relres = legacyDiagnostics(k).solve_relres;
    diagnostics(k).boundary_trace_relres = legacyDiagnostics(k).bndry_relres;
end
end
