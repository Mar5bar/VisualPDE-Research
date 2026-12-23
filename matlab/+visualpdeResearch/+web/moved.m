function v = moved(v, shift)
%MOVED The fields v with the coordinates moved by some half steps along each axis.
%   Bump and Gauss read their coordinates from the fields, so a derivative of an expression
%   (docs/decisions/0018) moves them there.
axisNames = ["x" "y"];
for d = find(shift)
    a = axisNames(d);
    v.("v_" + a) = v.("v_" + a) + shift(d) / 2 * v.("v_d" + a);
end
end
