function save_resolvent_cache(cacheFile, cacheId, targetPoints, resolventCache, cfg)
%SAVE_RESOLVENT_CACHE  Write the resolvent cache (creates the cache folder if needed).
%
%   load_resolvent_cache can still read the legacy schema
%   (cache_id / targets / resdb), but new files use the current one only.

cacheDir = fileparts(cacheFile);
if ~isempty(cacheDir) && ~isfolder(cacheDir)
    mkdir(cacheDir);
end

save(cacheFile, 'cacheId', 'targetPoints', 'resolventCache', 'cfg', '-v7.3');
end
