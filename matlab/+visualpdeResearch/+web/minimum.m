function r = minimum(varargin)
%MINIMUM Elementwise minimum of any number of arguments (the web's min).
r = varargin{1};
for k = 2:numel(varargin)
    r = min(r, varargin{k});
end
end
