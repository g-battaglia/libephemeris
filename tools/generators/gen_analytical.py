"""Build the offline harmonic ephemeris from a local, pinned DE441 kernel.

This is a numerical Fourier continuation, not a transcription of another
planetary theory. The central 6001 years use less than half of the training
period; the taper and its first seven derivatives vanish at the artificial
period boundary. Only the interior is ever evaluated. Training RMS here is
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
MIDPOINT = 1721425.5
PERIOD = 4400000.0
SAMPLES = 1 << 22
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


def sample(kernel, target, sun):
    """Keep the solar reflex motion separate and the lunar orbit geocentric."""
    series = np.empty((SAMPLES, 3))
    for start in range(0, SAMPLES, BATCH):
        section = slice(start, start + BATCH)
        dates = MIDPOINT + PERIOD * (np.arange(start, start + BATCH) / SAMPLES - 0.5)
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
    # One shared exponent per bin; almost 31 significant bits for the
    # largest component. Store the scale itself to avoid runtime pow calls.
    _, exp = np.frexp(np.max(abs(values), axis=1))
    scale = np.ldexp(np.ones(len(exp)), exp - 31)
    words = np.rint(values / scale[:, None])
    if np.any(abs(words) > 2**31 - 1):
        raise OverflowError('harmonic quantization overflow')
    records = np.empty(len(bins), dtype=[('bin', '<u4'), ('scale', '<f8'), ('words', '<i4', 6)])
    records['bin'], records['scale'], records['words'] = bins, scale, words
    return records.tobytes()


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
    manifest = dict(model='DE441-H1', kernel_sha256=KERNEL_SHA256, midpoint_tdb=MIDPOINT,
                    period_days=PERIOD, samples=SAMPLES, jplephem=jplephem.__version__,
                    numpy=np.__version__, scipy=scipy.__version__, channels={})
    # Smoothstep of cos²: the window is >= 1/2 over the public domain.
    s = np.sin(np.pi * (np.arange(SAMPLES) / SAMPLES - 0.5))**2
    window = (1 - s)**4 * (1 + s * (4 + s * (10 + 20 * s)))
    with SPK.open(args.kernel) as kernel:
        sun = sample(kernel, 10, None)
        for target, budget in BUDGET.items():
            series = sun if target == 10 else sample(kernel, target, sun)
            payload = encode(series, window, budget)
            (args.output / f'{target}.bin').write_bytes(payload)
            manifest['channels'][target] = dict(terms=len(payload)//36, budget_au=budget,
                                               sha256=hashlib.sha256(payload).hexdigest())
            print(target, len(payload), flush=True)
    (args.output / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')


if __name__ == '__main__':
    main()
