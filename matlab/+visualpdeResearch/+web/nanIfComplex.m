function r = nanIfComplex(r)
%NANIFCOMPLEX Replace complex values with NaN, as NumPy does.
%   MATLAB gives complex results for sqrt, log or fractional powers of negative numbers, where
%   NumPy (and so the Python package) gives NaN.
if ~isreal(r)
    r(imag(r) ~= 0) = NaN;
    r = real(r);
end
end
