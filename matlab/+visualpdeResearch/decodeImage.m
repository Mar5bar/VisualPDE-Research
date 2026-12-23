function pixels = decodeImage(uri)
%DECODEIMAGE The channels of a PNG data URI from 0 to 1, as rows x columns x RGBA, bottom row first.
arguments
    uri (1,1) string
end
f = tempname + ".png";
cleanup = onCleanup(@() delete(f));
fid = fopen(f, "w");
fwrite(fid, matlab.net.base64decode(extractAfter(uri, "base64,")), "uint8");
fclose(fid);
[raw, map, alpha] = imread(f);
if isempty(map)
    colours = scaled(raw);
    if size(colours, 3) == 1
        colours = repmat(colours, 1, 1, 3);
    end
else
    colours = ind2rgb(raw, map);
end
if isempty(alpha)
    alpha = ones(size(raw, 1:2));
end
pixels = flipud(cat(3, colours, scaled(alpha)));
end

function values = scaled(raw)
values = double(raw);
if isinteger(raw)
    values = values / double(intmax(class(raw)));
end
end
