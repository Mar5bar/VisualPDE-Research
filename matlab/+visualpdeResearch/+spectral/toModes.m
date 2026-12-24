function u = toModes(u, symmetries)
%TOMODES Transform a species' unknowns into the amplitudes of the modes of the Laplacian.
%   symmetries has an entry per dimension: "periodic", "even" or "odd". The unknowns are one
%   period of a periodic dimension, all the nodes of an even one and the inner nodes of an odd
%   one. The cosine and sine transforms use fft, as dct and dst need toolboxes.

if isequal(symmetries, ["periodic" "periodic"])
    u = fft2(u) / numel(u);
    return
end
for d = 1:numel(symmetries)
    n = size(u, d);
    idx = repmat({':'}, 1, ndims(u));
    switch symmetries(d)
        case "periodic"
            u = fft(u, [], d) / n;
        case "even"
            u = fft(visualpdeResearch.spectral.wholePeriod(u, d, "even"), [], d) / (2 * (n - 1));
            idx{d} = 1:n;
            u = u(idx{:});
        case "odd"
            u = 1i * fft(visualpdeResearch.spectral.wholePeriod(padded(u, d), d, "odd"), [], d) ...
                / (2 * (n + 1));
            idx{d} = 2:n + 1;
            u = u(idx{:});
    end
end
end

function u = padded(u, d)
% The field with its zeros at both ends of dimension d.
shape = size(u);
shape(d) = 1;
u = cat(d, zeros(shape), u, zeros(shape));
end
