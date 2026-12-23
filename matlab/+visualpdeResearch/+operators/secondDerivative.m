function du = secondDerivative(lo, u, hi, h)
%SECONDDERIVATIVE Centred second derivative from every node and its neighbours.
du = (hi - 2 * u + lo) / h^2;
end
