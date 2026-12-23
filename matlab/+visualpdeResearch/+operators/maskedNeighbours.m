function [lo, hi] = maskedNeighbours(u, d, g, h, outside)
%MASKEDNEIGHBOURS Neighbours along dimension d, with Neumann or Robin ghosts outside a mask.
%   outside is a 1-by-2 cell marking the nodes whose low and high neighbours are outside the
%   domain, and g holds the normal derivatives there. A node with both outside has nothing to
%   mirror, so its ghosts are extrapolated from the node itself.
[lo, hi] = visualpdeResearch.operators.shifted(u, d);
both = outside{1} & outside{2};
ghostLo = hi + 2 * h * g{1};
ghostHi = lo + 2 * h * g{2};
extrapolatedLo = u + h * g{1};
extrapolatedHi = u + h * g{2};
ghostLo(both) = extrapolatedLo(both);
ghostHi(both) = extrapolatedHi(both);
lo(outside{1}) = ghostLo(outside{1});
hi(outside{2}) = ghostHi(outside{2});
end
