"""Reproduce each changed outcome and capture every provider in the request."""
import json

from bitdiff import outcome
from check_rotation_capture import decode
from common import SITE, KERNELS, configure, dump
from extract_full_changed_rows import replay_inputs, replay_options

p = replay_options(__doc__)
p.add_argument("--role", choices=("baseline", "candidate"), required=True)
a = p.parse_args()
with replay_inputs(a) as (e, data, assist, build, rows):
    out = []
    configuration = None
    for old, new in rows:
        assert dump(old[:5]) == dump(new[:5])
        mode, tier, index, api, params, prior = old
        args = decode(params)
        if configuration != (mode, tier):
            configure(e, mode, tier)
            ctx = e.EphemerisContext(str(data), KERNELS[tier])
            ctx.set_topo(*SITE)
            configuration = (mode, tier)
        fn = getattr(ctx, api.removeprefix("context.")) if api.startswith("context.") else getattr(e, api)
        tok = e.start_tracing()
        try:
            got = outcome(fn, args)
            trace = e.get_trace_results()
        finally:
            tok.reset()
        expected = prior if a.role == 'baseline' else new[-1]
        if dump(got) != dump(expected):
            raise ValueError(f'{a.role} could not reproduce {mode}/{tier}/{api} #{index}')
        out.append(dict(request=old[:5], trace=trace, result=got))
    print(json.dumps(dict(role=a.role, build=build, assist=assist, rows=out), allow_nan=False))
