function out = maskedAlong(u, d, offset, g, h, inside)
%MASKEDALONG The values offset nodes along dimension d, with Neumann or Robin ghosts.
%   The boundary passes through the last node before the first one that isn't inside. Where the
%   domain is too thin to mirror, the ghost is extrapolated from that node.
size_ = abs(offset);
step = sign(offset);
flux = h * g{1 + (offset > 0)};
out = moved(u, d, offset);
reached = inside; % the nodes with only the domain between them and their target
for k = 1:size_
    m = size_ - k + 1;
    within = moved(inside, d, step * k) > 0;
    mirror = step * (k - 1 - m);
    ghost = moved(u, d, mirror) + 2 * m * flux;
    extrapolated = moved(u, d, step * (k - 1)) + m * flux;
    thin = ~(moved(inside, d, mirror) > 0);
    ghost(thin) = extrapolated(thin);
    first = reached & ~within;
    out(first) = ghost(first);
    reached = reached & within;
end
end

function out = moved(u, d, offset)
% The values offset nodes along dimension d, or zero beyond the ends.
order = [d setdiff(1:max(2, ndims(u)), d)];
v = permute(u, order);
n = size(v, 1);
out = zeros(size(v));
index = (1:n) + offset;
within = index >= 1 & index <= n;
out(within, :) = v(index(within), :);
out = ipermute(out, order);
end
