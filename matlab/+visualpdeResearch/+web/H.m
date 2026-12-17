function r = H(s, edge)
%H Smoothed Heaviside function, as on the web: GLSL smoothstep(-0.01, 0.01, s - edge).
arguments
    s
    edge = 0
end
r = min(max((s - edge + 0.01) / 0.02, 0), 1);
r = r.^2 .* (3 - 2*r);
end
