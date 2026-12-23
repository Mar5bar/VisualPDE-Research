function du = firstDerivative(lo, hi, h)
%FIRSTDERIVATIVE Centred first derivative from the neighbours of every node.
du = (hi - lo) / (2 * h);
end
