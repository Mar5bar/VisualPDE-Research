function div = maskedFluxDivergence(lo, u, hi, coeff, d, h, edges, mirrored)
%MASKEDFLUXDIVERGENCE d/dx (D du/dx) along dimension d at the nodes inside a mask.
%   edges lists the nodes with a neighbour outside (maskEdges). mirrored says whether the values
%   outside are Neumann or Robin ghosts, which put the boundary on the node itself, rather than
%   Dirichlet values. D isn't read outside, where the species it depends on may have no meaning.
if isscalar(coeff)
    % What the rest comes to at every node, including the edges.
    div = (coeff / h^2) * (lo + hi - 2 * u);
    return
end
[cLo, cHi] = visualpdeResearch.operators.shifted(coeff, d);
cLo(edges.lo) = coeff(edges.lo);
cHi(edges.hi) = coeff(edges.hi);
div = ((coeff + cHi) .* (hi - u) - (coeff + cLo) .* (u - lo)) / (2 * h^2);
if mirrored
    % Half control volumes, with the centred slope at the edge.
    k = edges.onlyLo;
    centred = (hi(k) - lo(k)) / 2;
    div(k) = ((coeff(k) + cHi(k)) .* (hi(k) - u(k)) - 2 * coeff(k) .* centred) / h^2;
    k = edges.onlyHi;
    centred = (hi(k) - lo(k)) / 2;
    div(k) = (2 * coeff(k) .* centred - (coeff(k) + cLo(k)) .* (u(k) - lo(k))) / h^2;
end
end
