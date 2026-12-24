function [lo, hi] = maskedNeighbours(u, d, g, h, edges)
%MASKEDNEIGHBOURS Neighbours along dimension d, with Neumann or Robin ghosts outside a mask.
%   edges lists the nodes inside the domain whose low and high neighbours are outside it
%   (maskEdges), and g holds the normal derivatives there. A node with both outside has nothing
%   to mirror, so its ghosts are extrapolated from the node itself.
[lo, hi] = visualpdeResearch.operators.shifted(u, d);
ghostLo = hi(edges.lo) + 2 * h * at(g{1}, edges.lo);
ghostHi = lo(edges.hi) + 2 * h * at(g{2}, edges.hi);
lo(edges.lo) = ghostLo;
hi(edges.hi) = ghostHi;
lo(edges.both) = u(edges.both) + h * at(g{1}, edges.both);
hi(edges.both) = u(edges.both) + h * at(g{2}, edges.both);
end

function values = at(g, nodes)
values = g;
if ~isscalar(g)
    values = g(nodes);
end
end
