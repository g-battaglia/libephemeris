"""Independent no-speed position grids for exact captured position and velocity deltas."""

import json
import math

import numpy as np

from common import configure, SITE, KERNELS
from check_rotation_capture import decode, position_result, check_rates
from extract_full_changed_rows import replay_inputs, replay_options

p = replay_options(__doc__)
p.add_argument("--kind", choices=("node", "assist"), required=True)
a = p.parse_args()
with replay_inputs(a) as (e, data, assist, build, rows):
    out = []
    config = None
    for left, right in rows:
        assert left[:5] == right[:5]
        mode, tier, index, api, params, old = left
        epoch, body, flags = decode(params)
        if (a.kind == 'node') != (body == 11):
            continue
        candidate, returned = position_result(right[-1])
        if not returned & (e.FLG_SPEED | e.FLG_SPEED3):
            assert not any(candidate[3:])
            continue
        if config != (mode, tier):
            configure(e, mode, tier)
            ctx = e.EphemerisContext(str(data), KERNELS[tier])
            ctx.set_topo(*SITE)
            config = (mode, tier)
        engine = ctx if api.startswith('context.') else e
        tt = sum(engine.get_timescale().ut1_jd(epoch)) if api.endswith('_ut') else epoch
        source = 'Skyfield' if a.kind == 'node' else 'ASSIST'
        f = flags & ~(e.FLG_SPEED | e.FLG_SPEED3)
        control, control_returned = position_result(old)
        assert returned == control_returned and right[-1]["warnings"] == old["warnings"]

        def sample(t):
            token = e.start_tracing()
            try:
                x, ret = engine.calc(t, body, f)
                trace = e.get_trace_results()
                if a.kind == 'node' and trace.get(body) == 'LEB':
                    return None, ret  # data-v4 has a separate stored-tangent oracle
                assert trace.get(body) == source, (body, t, trace)
                assert all(map(math.isfinite, x))
                return np.array(x[:3]), ret
            finally:
                token.reset()

        central, rf = sample(tt)

        if central is None:
            continue
        assert tuple(central) == candidate[:3]
        xyz = bool(returned & e.FLG_XYZ)
        rad = bool(returned & e.FLG_RADIANS) and not xyz
        period = 2 * math.pi if rad else 360.0

        def delta(x):
            d = x - central
            if not xyz:
                d[0] = math.remainder(d[0], period)
            return d

        references = []
        for h in (1/128, 1/256, 1/512, 1/1024):
            p = [delta(sample(tt+j*h)[0]) for j in (-2,-1,1,2)]
            rate = (8*(p[2]-p[1])-(p[3]-p[0])) / (12*h)
            references.append(dict(h=h, rate=rate.tolist()))
        out.append(dict(request=left[:5], flags=returned, source=source, center_error=(central - np.array(candidate[:3])).tolist(), candidate=candidate, control=control, references=references))
        check_rates(out[-1])
    assert out
    print(json.dumps(dict(build=build, kind=a.kind, count=len(out), assist=assist, rows=out), allow_nan=False))
