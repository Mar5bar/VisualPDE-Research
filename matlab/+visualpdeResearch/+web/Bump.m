function b = Bump(v, varargin)
%BUMP Smooth bump of height 1, as on the web: Bump(X, Y, r), or Bump(X, r) centred at L_y/2.
%   v holds the coordinates (v.v_x, and v.v_y in 2D). In 1D the y offset is zero.
twoD = isfield(v, "v_y");
if numel(varargin) == 2
    [mx, radius] = varargin{:};
    my = centreY(v, twoD);
elseif numel(varargin) == 3
    [mx, my, radius] = varargin{:};
else
    error("visualpdeResearch:expression", "Bump takes 2 or 3 arguments, not %d.", numel(varargin));
end
dy = 0;
if twoD
    dy = v.v_y - my;
end
rsq = ((v.v_x - mx).^2 + dy.^2) ./ radius.^2;
inside = rsq < 1;
b = zeros(size(rsq));
b(inside) = exp(1 - 1 ./ (1 - rsq(inside)));
end

function my = centreY(v, twoD)
my = 0;
if twoD
    my = v.v_L_y / 2;
end
end
