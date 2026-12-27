function is_connected = graph_is_connected(G)
% GRAPH_IS_CONNECTED    Assesses whether a graph is fully connected.
%
%   is_connected = GRAPH_IS_CONNECTED(graph) tests whether the graph is
%   fully connected. Graph must be a graph, a 2D logical matrix, or a data type that
%   may be converted to a 2D logical matrix; is_connected is true if the graph is
%   connected, otherwise false.

if isa(G, 'graph')
    G = adjacency(G);
end

% Iterative traversal avoids the MATLAB recursion limit for large atlases.
visited = false(size(G, 1), 1);
queue = zeros(size(G, 1), 1);
queue(1) = 1;
visited(1) = true;
head = 1;
tail = 1;
while head <= tail
    neighbors = find(G(queue(head), :) & ~visited.');
    visited(neighbors) = true;
    queue(tail + (1:numel(neighbors))) = neighbors(:);
    tail = tail + numel(neighbors);
    head = head + 1;
end
is_connected = all(visited);
end
