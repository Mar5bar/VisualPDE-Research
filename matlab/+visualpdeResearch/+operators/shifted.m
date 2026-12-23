function [lo, hi] = shifted(u, d)
%SHIFTED The values one node down and up dimension d, repeating the end nodes.
order = [d setdiff(1:max(2, ndims(u)), d)];
v = permute(u, order);
lo = ipermute(v([1 1:end - 1], :), order);
hi = ipermute(v([2:end end], :), order);
end
