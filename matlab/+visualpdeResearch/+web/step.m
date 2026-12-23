function r = step(edge, s)
%STEP 1 where s is at least edge, and 0 elsewhere, as in GLSL.
r = double(s >= edge);
r(isnan(s + edge)) = NaN;
end
