function r = mix(a, b, s)
%MIX The weighted mean of a and b, with weight s for b, as in GLSL.
r = a .* (1 - s) + b .* s;
end
