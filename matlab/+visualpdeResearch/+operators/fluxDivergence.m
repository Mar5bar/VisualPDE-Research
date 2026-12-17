function div = fluxDivergence(padded, coeff, d, h, periodic)
%FLUXDIVERGENCE d/dx (D du/dx) along dimension d, in conservative flux form.
%   padded is the field with ghosts along d, and coeff (D) is given at the nodes. Ends that
%   aren't periodic use half control volumes.
order = [d setdiff(1:max(2, ndims(padded)), d)];
v = permute(padded, order);
u = v(2:end - 1, :);
c = permute(coeff + zeros(size(ipermute(u, order))), order);
c = reshape(c, size(u));
flux = 0.5 * (c(2:end, :) + c(1:end - 1, :)) .* diff(u, 1, 1) / h;
div = zeros(size(u));
div(2:end - 1, :) = (flux(2:end, :) - flux(1:end - 1, :)) / h;
if periodic
    div(1, :) = (flux(1, :) - flux(end, :)) / h;
    div(end, :) = div(1, :);
else
    uxLo = (u(2, :) - v(1, :)) / (2 * h);
    uxHi = (v(end, :) - u(end - 1, :)) / (2 * h);
    div(1, :) = 2 * (flux(1, :) - c(1, :) .* uxLo) / h;
    div(end, :) = 2 * (c(end, :) .* uxHi - flux(end, :)) / h;
end
div = ipermute(div, order);
end
