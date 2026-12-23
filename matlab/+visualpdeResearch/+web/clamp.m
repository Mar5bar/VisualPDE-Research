function r = clamp(s, low, high)
%CLAMP The value in [low, high] nearest to s, as in GLSL.
r = min(max(s, low), high);
end
