function [lo, hi] = shifted(u, d)
%SHIFTED The values one node down and up dimension d, repeating the end nodes.
if d == 1
    lo = u([1 1:end - 1], :);
    hi = u([2:end end], :);
else
    lo = u(:, [1 1:end - 1]);
    hi = u(:, [2:end end]);
end
end
