# Reading images, whose package is slow to load (docs/decisions/0017).
module VisualPDEResearchPNGExt

using PNGFiles: PNGFiles
using VisualPDEResearch: VisualPDEResearch

function VisualPDEResearch.decode_png(bytes)
    # A gamma of 1 leaves the values as they are in the file, as the other backends do.
    image = PNGFiles.load(IOBuffer(bytes); gamma=1.0, expand_paletted=true)
    pixels = PNGFiles.RGBA{Float64}.(image)
    return map((:r, :g, :b, :alpha)) do channel
        getfield.(pixels, channel)
    end
end

end
