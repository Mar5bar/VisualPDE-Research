function u = fromModes(u, symmetries)
%FROMMODES Invert toModes.

if isequal(symmetries, ["periodic" "periodic"])
    % The field is real, so its modes come in conjugate pairs.
    u = ifft2(u, "symmetric") * numel(u);
    return
end
for d = 1:numel(symmetries)
    n = size(u, d);
    if symmetries(d) == "periodic"
        u = ifft(u, [], d) * n;
        continue
    end
    % The cosine and sine transforms are their own inverses, but for their scaling.
    scale = 2 * (n - 1);
    if symmetries(d) == "odd"
        scale = 2 * (n + 1);
    end
    along = repmat("none", 1, d);
    along(d) = symmetries(d);
    u = visualpdeResearch.spectral.toModes(u, along) * scale;
end
u = real(u);
end
