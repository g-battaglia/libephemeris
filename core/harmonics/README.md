# DE441-H1 harmonic coefficients

The optional `analytical` feature of `libephemeris-core` uses these immutable
Fourier coefficients. They are a project-specific approximation to the
[NASA/JPL DE441 solution](https://ssd.jpl.nasa.gov/doc/Park.2021.AJ.DE440.pdf),
not a JPL product, an independent orbit determination or a new LEB inventory.
JPL does not endorse this package. See the [JPL data-use FAQ](https://ssd.jpl.nasa.gov/faq.html).

`tools/generators/gen_analytical.py` in the LibEphemeris repository generates
`data/manifest.json` and the eleven tables. Each record is 36 bytes, little
endian: frequency index (`u32`), shared scale (`f64`), then three cosine
and three sine coefficients (`i32`, multiply by the scale to obtain AU).
The argument is 2π times index times (JD TDB − 1721425.5) / 4400000.
The series represents a **windowed** position; evaluating the coefficients
without dividing by the original taper does not yield a physical state.
The padded fit period is not the supported date range. No download or
code generation is required to build the crate.
