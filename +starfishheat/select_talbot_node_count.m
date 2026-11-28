function numNodes = select_talbot_node_count(t, talbotCfg)
%SELECT_TALBOT_NODE_COUNT  Talbot node count N for time t (more nodes for small t).

numNodes = talbotCfg.base_num_nodes;

if ~isfield(talbotCfg, 'use_time_adaptive_nodes') || ~talbotCfg.use_time_adaptive_nodes
    return;
end

if t <= talbotCfg.time_threshold_1
    numNodes = talbotCfg.num_nodes_small_t;
elseif t <= talbotCfg.time_threshold_2
    numNodes = talbotCfg.num_nodes_mid_t;
else
    numNodes = talbotCfg.num_nodes_large_t;
end
end
