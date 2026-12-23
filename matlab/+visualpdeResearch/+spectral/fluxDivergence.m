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
end
