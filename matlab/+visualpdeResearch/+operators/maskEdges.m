function edges = maskEdges(inside, d)
%MASKEDGES The nodes inside a mask that have a neighbour along dimension d outside it.
%   edges has fields lo and hi, the nodes whose low and high neighbours are outside, both, those
%   in each, and onlyLo and onlyHi, the rest of each. Beyond the ends of the grid is outside.
[lo, hi] = visualpdeResearch.operators.shifted(inside, d);
if d == 1
    lo(1, :) = false;
    hi(end, :) = false;
else
    lo(:, 1) = false;
    hi(:, end) = false;
end
noLo = inside & ~lo;
noHi = inside & ~hi;
edges = struct("lo", find(noLo), "hi", find(noHi), "both", find(noLo & noHi), ...
    "onlyLo", find(noLo & hi), "onlyHi", find(noHi & lo));
end
