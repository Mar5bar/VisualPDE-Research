function r = smoothstep(low, high, s)
%SMOOTHSTEP A smooth step from 0 at low to 1 at high, as in GLSL.
r = min(max((s - low) ./ (high - low), 0), 1);
r = r.^2 .* (3 - 2*r);
end
