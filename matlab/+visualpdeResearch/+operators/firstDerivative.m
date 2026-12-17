function du = firstDerivative(padded, d, h)
%FIRSTDERIVATIVE Centred first derivative along dimension d of a field padded with ghosts.
order = [d setdiff(1:max(2, ndims(padded)), d)];
v = permute(padded, order);
du = ipermute((v(3:end, :) - v(1:end - 2, :)) / (2 * h), order);
end
