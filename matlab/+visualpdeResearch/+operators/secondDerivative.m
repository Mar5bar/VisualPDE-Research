function du = secondDerivative(padded, d, h)
%SECONDDERIVATIVE Centred second derivative along dimension d of a field padded with ghosts.
order = [d setdiff(1:max(2, ndims(padded)), d)];
v = permute(padded, order);
du = ipermute((v(3:end, :) - 2 * v(2:end - 1, :) + v(1:end - 2, :)) / h^2, order);
end
