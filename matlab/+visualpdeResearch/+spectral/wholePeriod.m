function whole = wholePeriod(u, d, symmetry)
%WHOLEPERIOD Continue a field on all of its nodes along dimension d to one whole period.

last = size(u, d);
idx = repmat({':'}, 1, ndims(u));
if symmetry == "periodic"
    idx{d} = 1:last - 1;
    whole = u(idx{:});
    return
end
idx{d} = last - 1:-1:2;
mirrored = u(idx{:});
if symmetry == "odd"
    mirrored = -mirrored;
end
whole = cat(d, u, mirrored);
end
