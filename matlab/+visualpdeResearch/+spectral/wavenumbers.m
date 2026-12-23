function k = wavenumbers(count, symmetry, h)
%WAVENUMBERS The wavenumber of each of the modes along a dimension with count unknowns.

switch symmetry
    case "periodic"
        k = 2 * pi / (count * h) * min(0:count - 1, count:-1:1);
    case "even"
        k = pi * (0:count - 1) / ((count - 1) * h);
    case "odd"
        k = pi * (1:count) / ((count + 1) * h);
end
end
