function out = along(u, d, offset, kind, g, h, repeated)
%ALONG The values offset nodes along dimension d from every node.
%   The other arguments, and the values beyond the ends, are those of neighbours.
n = size(u, d);
index = (0:n - 1) + offset;
if kind(1) == "periodic"
    index = mod(index, n - repeated);
else
    index = min(max(index, 0), n - 1);
end
if d == 1
    out = u(index + 1, :);
else
    out = u(:, index + 1);
end
if kind(1) == "periodic"
    return
end
e = 1 + (offset > 0);
beyond = abs(offset);
for k = 1:min(beyond, n)
    values = visualpdeResearch.operators.ghost(u, d, e, beyond - k + 1, kind(e), g{e}, h);
    at = k;
    if e == 2
        at = n + 1 - k;
    end
    if d == 1
        out(at, :) = values;
    else
        out(:, at) = values;
    end
end
end
