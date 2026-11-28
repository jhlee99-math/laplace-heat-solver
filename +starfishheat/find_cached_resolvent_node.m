function cacheIndex = find_cached_resolvent_node(cachedSValues, s)
%FIND_CACHED_RESOLVENT_NODE  Index of s in the cache (relative tol 1e-13), or 0 if absent.

if isempty(cachedSValues)
    cacheIndex = 0;
    return;
end

tol = 1e-13 * max(1, abs(s));
cacheIndex = find(abs(cachedSValues - s) <= tol, 1);

if isempty(cacheIndex)
    cacheIndex = 0;
end
end
