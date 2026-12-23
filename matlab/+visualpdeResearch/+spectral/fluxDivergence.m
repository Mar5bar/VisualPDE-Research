function div = fluxDivergence(u, coeff, d, symmetry, h)
%FLUXDIVERGENCE d/dx (D du/dx) along dimension d, with D (coeff) given at the nodes.

import visualpdeResearch.spectral.derivative
if isscalar(coeff)
    div = coeff * derivative(u, d, symmetry, h, 2);
    return
end
opposite = dictionary(["periodic" "even" "odd"], ["periodic" "odd" "even"]);
flux = coeff .* derivative(u, d, symmetry, h, 1);
div = derivative(flux, d, opposite(symmetry), h, 1);
steps = size(u, d) - 1;
if symmetry == "odd" || (symmetry == "periodic" && mod(steps, 2) == 1)
    return
end
% First derivatives can't see the sawtooth, the grid's finest mode, so without this it would
% never decay. It diffuses at the mean rate.
along = ones(1, max(d, 2));
along(d) = steps + 1;
sawtooth = reshape((-1) .^ (0:steps), along);
weights = ones(along) / steps;
weights([1 end]) = weights([1 end]) / 2;
average = @(f) sum(f .* weights, d);
div = div - (pi / h)^2 * average(coeff) .* average(u .* sawtooth) .* sawtooth;
end
