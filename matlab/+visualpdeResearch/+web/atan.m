function r = atan(y, x)
%ATAN The inverse tangent of y, or the angle of the point (x, y), as in GLSL.
if nargin == 2
    r = atan2(y, x);
else
    r = builtin("atan", y);
end
end
