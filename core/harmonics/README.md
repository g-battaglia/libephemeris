# DE441-H1 harmonic coefficients

The optional `analytical` feature of `libephemeris-core` uses these immutable
coefficients. This is a project-specific approximation to the
[NASA/JPL DE441 solution](https://ssd.jpl.nasa.gov/doc/Park.2021.AJ.DE440.pdf),
not a JPL product, an independent orbit determination or a new LEB inventory.
JPL does not endorse this package. See the [JPL data-use FAQ](https://ssd.jpl.nasa.gov/faq.html).

`tools/generators/gen_analytical.py` generates `data/manifest.json` and eleven
little-endian tables. No kernel, network, decompression or generation is
required at build or import. Each table starts with 28 `u32` byte offsets
relative to the following payload. The first span covers the whole DE441
interval, then twelve left/right pairs use periods divided by successive
powers of three. The last two spans contain eight-day, degree-15 endpoint
Chebyshev fits (16 triples of `f64` in ascending order, AU).

Each Fourier span begins with a `u32` length in bytes for its wide run. The
remaining records form a narrow run. A record is a `u32` frequency index
(low 24 bits) and shared exponent (high byte biased by 128), followed by XYZ
cosine and sine mantissas (`i32` wide, `i16` narrow). Multiply by two raised
to the decoded exponent to obtain AU. The argument is the frequency times
2π times the TDB displacement from the span midpoint divided by the period.
Divide the sum by the original cosine-to-the-sixth taper in half-phase.
Quintic blends join adjacent fits between 22% and 25% of the wider period
from each edge. All terms including taper and blends are differentiated.
The runtime reads at most two spans per channel and never unpacks a table.
