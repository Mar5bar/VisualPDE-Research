function du = derivative(u, d, symmetry, h, order)
%DERIVATIVE Differentiate a field along dimension d, by differentiating its Fourier series.
%   A field with no-flux ends continues evenly beyond them, and one that is zero at its ends
%   continues oddly, so each is part of a periodic field. symmetry says which: "periodic",
%   "even" or "odd" (docs/decisions/0013).

steps = size(u, d) - 1;
whole = visualpdeResearch.spectral.wholePeriod(u, d, symmetry);
count = size(whole, d);
k = [0:floor(count / 2), -(ceil(count / 2) - 1):-1];
factor = (2i * pi / (count * h) * k) .^ order;
if mod(order, 2) == 1 && mod(count, 2) == 0
    factor(count / 2 + 1) = 0; % the sawtooth's slope is zero at every node
end
shape = ones(1, max(d, 2));
shape(d) = count;
du = real(ifft(fft(whole, [], d) .* reshape(factor, shape), [], d));
idx = repmat({':'}, 1, ndims(u));
idx{d} = mod(0:steps, count) + 1;
du = du(idx{:});
end
