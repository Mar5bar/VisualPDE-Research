function div = fluxDivergence(lo, u, hi, coeff, d, h, periodic, repeated)
%FLUXDIVERGENCE d/dx (D du/dx) along dimension d, in conservative flux form.
%   lo and hi are the neighbours of u along d, and coeff (D) is a number or is given at the
%   nodes. Ends that aren't periodic use half control volumes. repeated says whether the last
%   node of a periodic species repeats the first.
if isscalar(coeff)
    % What the rest comes to at every node, including the ends.
    div = (coeff / h^2) * (lo + hi - 2 * u);
    return
end
order = [d setdiff(1:max(2, ndims(u)), d)];
v = permute(u, order);
c = permute(coeff + zeros(size(u)), order);
flux = 0.5 * (c(2:end, :) + c(1:end - 1, :)) .* diff(v, 1, 1) / h;
div = zeros(size(v));
div(2:end - 1, :) = (flux(2:end, :) - flux(1:end - 1, :)) / h;
if periodic && repeated
    div(1, :) = (flux(1, :) - flux(end, :)) / h;
    div(end, :) = div(1, :);
elseif periodic
    seam = 0.5 * (c(1, :) + c(end, :)) .* (v(1, :) - v(end, :)) / h;
    div(1, :) = (flux(1, :) - seam) / h;
    div(end, :) = (seam - flux(end, :)) / h;
else
    vLo = permute(lo, order);
    vHi = permute(hi, order);
    uxLo = (v(2, :) - vLo(1, :)) / (2 * h);
    uxHi = (vHi(end, :) - v(end - 1, :)) / (2 * h);
    div(1, :) = 2 * (flux(1, :) - c(1, :) .* uxLo) / h;
    div(end, :) = 2 * (c(end, :) .* uxHi - flux(end, :)) / h;
end
div = ipermute(div, order);
end
