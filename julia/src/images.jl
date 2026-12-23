# The images in a spec (I_S and I_T), sampled as the web does.

using Base64: base64decode

const PNG_PREFIX = "data:image/png;base64,"

"""The red, green, blue and alpha of a PNG's pixels, from the extension that PNGFiles loads."""
function decode_png end

"""
Return one channel of an image from 0 to 1, indexed `[column, row]` with the bottom row first.

`channel` is one of `"R"`, `"G"`, `"B"` and `"A"`, or empty for the mean of the first three.
"""
function image_channel(uri, channel)
    if isempty(methods(decode_png))
        throw(ArgumentError("Images need another package: run `using PNGFiles` first"))
    end
    red, green, blue, alpha = decode_png(base64decode(chopprefix(uri, PNG_PREFIX)))
    pixels = if isempty(channel)
        (red .+ green .+ blue) ./ 3
    else
        (R=red, G=green, B=blue, A=alpha)[Symbol(channel)]
    end
    return permutedims(reverse(pixels; dims=1))
end

"""The nearest pixel at fractions `across` and `up` an image, which its edges extend."""
function pixel(pixels, across, up)
    (isnan(across) || isnan(up)) && return NaN
    columns, rows = size(pixels)
    column = clamp(floor(across * columns), 0, columns - 1)
    row = clamp(floor(up * rows), 0, rows - 1)
    return pixels[Int(column)+1, Int(row)+1]
end
