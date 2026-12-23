function div = maskedFluxDivergence(lo, u, hi, coeff, d, h, outside, mirrored)
%MASKEDFLUXDIVERGENCE d/dx (D du/dx) along dimension d at the nodes inside a mask.
%   mirrored says whether the values outside are Neumann or Robin ghosts, which put the
%   boundary on the node itself, rather than Dirichlet values. D isn't read outside, where the
%   species it depends on may have no meaning.
c = coeff + zeros(size(u));
[cLo, cHi] = visualpdeResearch.operators.shifted(c, d);
faceLo = 0.5 * (c + cLo);
faceHi = 0.5 * (c + cHi);
faceLo(outside{1}) = c(outside{1});
faceHi(outside{2}) = c(outside{2});
slopeLo = (u - lo) / h;
slopeHi = (hi - u) / h;
width = h * ones(size(u));
if mirrored
    oneEnd = xor(outside{1}, outside{2});
    centred = visualpdeResearch.operators.firstDerivative(lo, hi, h);
    slopeLo(oneEnd & outside{1}) = centred(oneEnd & outside{1});
    slopeHi(oneEnd & outside{2}) = centred(oneEnd & outside{2});
    width(oneEnd) = h / 2;
end
div = (faceHi .* slopeHi - faceLo .* slopeLo) ./ width;
end
