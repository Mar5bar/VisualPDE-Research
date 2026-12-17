function g = Gauss(v, varargin)
%GAUSS Bivariate normal density, as on the web: Gauss(X, Y, sx, sy, rho), with shorter forms
%   Gauss(X, s) (centred at L_y/2), Gauss(X, Y, s) and Gauss(X, Y, sx, sy).
%   v holds the coordinates (v.v_x, and v.v_y in 2D). In 1D the y offset is zero.
twoD = isfield(v, "v_y");
a = varargin;
switch numel(a)
    case 2
        my = 0;
        if twoD
            my = v.v_L_y / 2;
        end
        a = {a{1}, my, a{2}, a{2}, 0};
    case 3
        a = {a{1}, a{2}, a{3}, a{3}, 0};
    case 4
        a = [a {0}];
    case 5
    otherwise
        error("visualpdeResearch:expression", "Gauss takes 2 to 5 arguments, not %d.", numel(a));
end
[mx, my, sx, sy, rho] = a{:};
dx = (v.v_x - mx) ./ sx;
dy = 0;
if twoD
    dy = (v.v_y - my) ./ sy;
end
q = (dx.^2 / 2 + dy.^2 / 2 - rho .* dx .* dy) ./ (1 - rho.^2);
g = exp(-q) ./ (2 * pi * sx .* sy .* sqrt(1 - rho.^2));
end
