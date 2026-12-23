function r = H(s, edge)
%H Smoothed Heaviside function, as on the web: GLSL smoothstep(-0.01, 0.01, s - edge).
arguments
    s
    edge = 0
end
r = visualpdeResearch.web.smoothstep(-0.01, 0.01, s - edge);
end
