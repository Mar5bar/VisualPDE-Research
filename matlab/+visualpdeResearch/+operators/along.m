function out = along(u, d, offset, kind, g, h, repeated)
%ALONG The values offset nodes along dimension d from every node.
%   The other arguments, and the values beyond the ends, are those of neighbours.
order = [d setdiff(1:max(2, ndims(u)), d)];
v = permute(u, order);
n = size(v, 1);
index = (0:n - 1) + offset;
if kind(1) == "periodic"
    out = v(mod(index, n - repeated) + 1, :);
else
    out = v(min(max(index, 0), n - 1) + 1, :);
    last = 1 + (offset > 0);
    fromEnd = 1:n;
    if last == 2
        fromEnd = n:-1:1;
    end
    size_ = abs(offset);
    for k = 1:min(size_, n)
        out(fromEnd(k), :) = visualpdeResearch.operators.ghost( ...
            v(fromEnd, :), size_ - k + 1, kind(last), g{last}, h);
    end
end
out = ipermute(out, order);
end
