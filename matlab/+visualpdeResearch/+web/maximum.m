function r = maximum(varargin)
%MAXIMUM Elementwise maximum of any number of arguments (the web's max).
r = varargin{1};
for k = 2:numel(varargin)
    r = max(r, varargin{k});
end
end
