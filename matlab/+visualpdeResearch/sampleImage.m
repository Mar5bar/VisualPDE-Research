function values = sampleImage(pixels, channel, across, up)
%SAMPLEIMAGE The nearest pixel at fractions across and up an image, held at its edges.
%   pixels comes from decodeImage. channel is "R", "G", "B" or "A", or "" for the mean of red,
%   green and blue. An undefined fraction gives an undefined value.
arguments
    pixels (:,:,4) double
    channel (1,1) string
    across double
    up double
end
[rows, columns, ~] = size(pixels);
column = min(max(floor(across * columns), 0), columns - 1);
row = min(max(floor(up * rows), 0), rows - 1);
index = 1 + row + rows * column;
if channel == ""
    layer = mean(pixels(:, :, 1:3), 3);
else
    layer = pixels(:, :, strfind("RGBA", channel));
end
values = reshape(layer(index), size(index));
values(isnan(across) | isnan(up)) = NaN;
end
