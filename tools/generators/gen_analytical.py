"""Build the offline harmonic ephemeris from a local, pinned DE441 kernel.

This is a numerical Fourier continuation, not a transcription of another
planetary theory. Successively shorter windows at both ends avoid dividing
by an almost-zero taper. Overlaps are blended with two continuous derivatives;
short endpoint polynomials close the final few days. Training RMS here is
NOT a bound on error; qualification uses other epochs and a separate reader.

Run from the root with a pinned Python environment, for example:
    python tools/generators/gen_analytical.py /data/de441.bsp core/harmonics/data
"""

import argparse
import hashlib
import json
from pathlib import Path

import jplephem
import numpy as np
import scipy
from jplephem.spk import SPK
from scipy.fft import rfft

KERNEL_SHA256 = '9a824e6a8ce3d39f8a513b17278ff7b7ad226f964c76d2019b0a51d8808d6ff5'
AU_KM = 149597870.7
START, END = -3100015.5, 8000016.5
LEVELS = 13
SAMPLES = 1 << 23
BATCH = 1 << 15
# Targets are NAIF IDs. Budgets are RMS vector norms (AU) of the discarded
# *windowed* components. Inner targets require tighter absolute budgets
# because of the short geocentric distance around inferior conjunction.
BUDGET = {10: 2e-8, 1: 2e-8, 2: 1e-8, 3: 6e-9, 4: 1.5e-8,
          5: 1.5e-7, 6: 3e-7, 7: 6e-7, 8: 8e-7, 9: 2e-6, 301: 3e-10}


def positions(kernel, center, target, dates):
    """Return geometric ICRF positions (AU), respecting the DE441 split."""
    xyz = np.empty((len(dates), 3))
    covered = np.zeros(len(dates), dtype=bool)
    for segment in reversed(kernel.segments):
        if (segment.center, segment.target) != (center, target):
            continue
        if segment.frame != 1 or segment.data_type != 2:
            raise ValueError('expected an ICRF type-2 segment')
        selected = (~covered) & (dates >= segment.start_jd) & (dates <= segment.end_jd)
        if selected.any():
            xyz[selected] = segment.compute(dates[selected]).T / AU_KM
            covered[selected] = True
    if not covered.all() or not np.isfinite(xyz).all():
        raise ValueError(f'incomplete source for {center} -> {target}')
    return xyz


def sample(kernel, target, sun, grid):
    """Keep the solar reflex motion separate and the lunar orbit geocentric."""
    series = np.empty((len(grid), 3))
    for start in range(0, len(grid), BATCH):
        section = slice(start, start + BATCH)
        dates = grid[section]
        if target == 301:
            series[section] = positions(kernel, 3, 301, dates) - positions(kernel, 3, 399, dates)
        else:
            series[section] = positions(kernel, 0, target, dates)
            if target != 10:
                series[section] -= sun[section]
    return series


def encode(series, window, budget):
    """Serialize ordered frequency, binary scale and six signed mantissas.

    Positive-frequency amplitudes are doubled except at DC and Nyquist.
    Starting the grid half a period before the origin gives the (-1)^k
    factor. The real sine coefficient is the negative imaginary part.
    """
    amplitudes = rfft(series * window[:, None], axis=0, norm='forward', workers=1)
    amplitudes[1:-1] *= 2
    amplitudes[1::2] *= -1
    power = np.sum(abs(amplitudes) ** 2, axis=1) / 2
    power[[0, -1]] *= 2
    order = np.argsort(power, kind='stable')
    discard = np.searchsorted(np.cumsum(power[order]), budget**2, side='right')
    bins = np.sort(order[discard:])
    values = np.column_stack((amplitudes[bins].real, -amplitudes[bins].imag))
    # Most perturbations are tiny. Keep a narrow term only if the
    # quantization step is below 1/4096 of the channel's RMS budget. Store
    # two fixed-stride runs to avoid branching or unpacking a table at load.
    _, exp = np.frexp(np.max(abs(values), axis=1))
    narrow = np.ldexp(np.ones(len(exp)), exp - 15) <= budget / 4096
    runs = []
    for mask, bits in ((~narrow, 32), (narrow, 16)):
        shift = exp[mask].astype(np.int64) - (bits - 1)
        words = np.rint(np.ldexp(values[mask], -shift[:, None]))
        # A rounded maximum may require one more bit. Increase the shared
        # exponent of that term rather than saturating a component.
        shift[np.any(abs(words) >= 2**(bits - 1), axis=1)] += 1
        words = np.rint(np.ldexp(values[mask], -shift[:, None]))
        biased = shift + 128
        if np.any((biased < 0) | (biased >= 256)) or np.any(bins[mask] >= 1 << 24):
            raise OverflowError('harmonic header overflow')
        records = np.empty(len(shift), dtype=[('header', '<u4'), ('words', f'<i{bits // 8}', 6)])
        records['header'], records['words'] = bins[mask] | (biased << 24), words
        runs.append(records.tobytes())
    return len(runs[0]).to_bytes(4, 'little') + b''.join(runs)


def layers():
    """Yield the full period followed by left and right inward continuations."""
    for level in range(LEVELS):
        period = (END - START) / 3**level
        count = max(128, 1 << int(np.ceil(np.log2(SAMPLES / 3**level))))
        fraction = np.arange(count) / count
        window = np.sin(np.pi * fraction)**6
        for left in ([START] if level == 0 else [START, END - period]):
            yield left, period, left + period * fraction, window
    # Only the innermost 5.23 days use these caps. Fit on eight days so
    # that the transition lies strictly inside the interpolating interval.
    x = np.cos(np.pi * (np.arange(16) + .5) / 16)
    for left in (START, END - 8):
        yield left, 8., left + 4 * (x + 1), None


def cap(series):
    """Compute three degree-15 Chebyshev expansions on the endpoint grid."""
    from scipy.fft import dct
    coefficients = dct(series, type=2, axis=0) / len(series)
    coefficients[0] /= 2
    return coefficients.astype('<f8').tobytes()


def main():
    """Write self-contained tables and a provenance manifest, never the source SPK."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('kernel', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    with args.kernel.open('rb') as stream:
        if hashlib.file_digest(stream, 'sha256').hexdigest() != KERNEL_SHA256:
            raise ValueError('unrecognized DE441 kernel')
    args.output.mkdir(parents=True, exist_ok=True)
    manifest = dict(model='DE441-H1', kernel_sha256=KERNEL_SHA256, domain_tdb=[START, END],
                    levels=LEVELS, samples=SAMPLES, jplephem=jplephem.__version__,
                    numpy=np.__version__, scipy=scipy.__version__, channels={})
    streams = {target: bytearray() for target in BUDGET}
    offsets = {target: [0] for target in BUDGET}
    with SPK.open(args.kernel) as kernel:
        for left, period, grid, window in layers():
            sun = sample(kernel, 10, None, grid)
            for target, budget in BUDGET.items():
                series = sun if target == 10 else sample(kernel, target, sun, grid)
                payload = cap(series) if window is None else encode(series, window, budget)
                streams[target].extend(payload)
                offsets[target].append(len(streams[target]))
            print(left, period, len(grid), sum(map(len, streams.values())), flush=True)
    for target, stream in streams.items():
        payload = np.asarray(offsets[target], dtype='<u4').tobytes() + stream
        (args.output / f'{target}.bin').write_bytes(payload)
        manifest['channels'][target] = dict(bytes=len(payload), budget_au=BUDGET[target],
                                           sha256=hashlib.sha256(payload).hexdigest())
    (args.output / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')


if __name__ == '__main__':
    main()
