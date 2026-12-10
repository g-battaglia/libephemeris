"""Combine the exact, independently generated full-corpus receipts.

Local qualification only: not an automatic release bitwise exemption. Every
non-rotation change has to be matched to one exact request and the actual
published/candidate words, then pass its component-specific model oracle.
"""

import argparse
from collections import Counter
import gzip
import hashlib
import json
import math
from pathlib import Path
import struct

PUBLISHED = "2fa6c48ca52446d8dd9c3009d91f58faac1851efd50bd19b1ae6fd0122c02bf1"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def key(request):
    return json.dumps(request, sort_keys=True, separators=(",", ":"))


def decode(value):
    if isinstance(value, dict):
        if "f64" in value:
            return struct.unpack(">d", bytes.fromhex(value["f64"]))[0]
        if "tuple" in value:
            return tuple(decode(x) for x in value["tuple"])
        if "list" in value:
            return [decode(x) for x in value["list"]]
        raise ValueError("unexpected encoding")
    return value


def indexed(rows):
    out = {}
    for row in rows:
        k = key(row["request"])
        assert k not in out, "duplicate evidence row"
        out[k] = row
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    root = args.root
    capture = root / "final-full"
    inputs = {}

    def load(p):
        inputs[str(p.relative_to(root))] = digest(p)
        return json.loads(p.read_text())

    rotation = load(capture / "rotation-qualification.json")
    for role in ("baseline", "candidate"):
        p = capture / f"{role}.jsonl.gz"
        inputs[str(p.relative_to(root))] = digest(p)
        assert rotation[f"{role}_sha256"] == inputs[str(p.relative_to(root))]
    assert rotation["count"] == 2100000
    assert sum(rotation["changes"].values()) == 1350
    failed = {(r["case"], r["index"]) for r in rotation["failures"]}
    assert len(failed) == len(rotation["failures"]) == 1166
    route_packets = {role: load(root / f"routes-{role}.json") for role in ("baseline", "previous", "candidate")}
    assert route_packets["baseline"]["build"]["wheel"]["sha256"] == PUBLISHED
    routes = {role: indexed(packet["rows"]) for role, packet in route_packets.items()}
    node = indexed(load(root / "node-frame-delta.json")["rows"])
    position_packet = load(root / "assist-position-full.json")
    rate_packet = load(root / "rates-assist-full.json")
    assist_position = indexed(position_packet["rows"])
    assist_rate = indexed(rate_packet["rows"])
    assert len(node) == 102 and len(assist_position) == 1064 and len(assist_rate) == 112
    expected = set(node) | set(assist_position)
    assert len(expected) == 1166
    assert set(assist_rate) <= set(assist_position)
    assert all(set(r) == expected for r in routes.values())
    seen = set()
    count = Counter()
    worst = Counter()
    with gzip.open(capture / "baseline.jsonl.gz", "rt") as a, gzip.open(capture / "candidate.jsonl.gz", "rt") as b:
        ah, bh = json.loads(next(a)), json.loads(next(b))
        assert ah["spec"] == bh["spec"]
        assist = ah["spec"].get("assist")
        assert assist, "full capture must authenticate ASSIST force data"
        assert all(packet.get("assist") == assist for packet in (*route_packets.values(), position_packet, rate_packet))
        assert ah["build"]["wheel"]["sha256"] == PUBLISHED
        for lines in zip(a, b, strict=True):
            if lines[0] == lines[1]:
                continue
            x, y = map(json.loads, lines)
            assert not isinstance(x, dict) and x[:5] == y[:5]
            request = x[:5]
            k = key(request)
            case = (f"{x[0]}/{x[1]}/{x[3]}", x[2])
            count["changed"] += 1
            if case not in failed:
                continue
            assert k in expected and k not in seen
            seen.add(k)
            a0, a1 = x[-1], y[-1]
            assert set(a0) == set(a1) == {"value", "warnings"}
            assert a0["warnings"] == a1["warnings"]
            assert routes["baseline"][k]["result"] == a0 and routes["candidate"][k]["result"] == a1
            v0, f0 = decode(a0["value"])
            v1, f1 = decode(a1["value"])
            assert f0 == f1 and len(v0) == len(v1) == 6
            body = request[4]["tuple"][1]
            provider = "Skyfield" if body == 11 else "ASSIST"
            assert all(r[k]["trace"].get(str(body)) == provider for r in routes.values())
            assert all(math.isfinite(v) for v in v0 + v1)
            if body == 11:
                r = node[k]
                assert v0[:3] == v1[:3] and r["flags"] == f1
                assert r["observed_delta"] == [b - a for a, b in zip(v0[3:], v1[3:])]
                d = r["residual"]
                unit = r["units"]
                if unit == "AU/day":
                    angle = math.hypot(*d) / math.hypot(*v1[:3]) * 206264.806247
                else:
                    angle = math.hypot(*d[:2]) * (3600.0 if unit == "deg/day" else 206264.806247)
                    assert abs(d[2]) < 1e-12
                assert angle <= 6e-5, (request, angle)
                worst["native_node_delta_arcsec_day"] = max(worst["native_node_delta_arcsec_day"], angle)
                count["native_node"] += 1
            else:
                r = assist_position[k]
                assert tuple(r["actual"]) == v1[:3]
                if r["metric"] == "angle_arcsec":
                    assert r["residual"] <= 2e-5 and r["radius_error_au"] <= 1e-12
                else:
                    assert r["metric"] == "vector_km" and r["residual"] <= 0.0001
                if r["site_error_m"] is not None:
                    assert r["site_error_m"] < 5.0
                if r["barycentric_origin_error_km"] is not None:
                    assert r["barycentric_origin_error_km"] < 0.3
                worst[r["metric"]] = max(worst[r["metric"]], r["residual"])
                # Positions and radial rates are invariant from the previously
                # integrated wheel for the newly corrected angular rates.
                prev = routes["previous"][k]["result"]
                pv, pf = decode(prev["value"])
                assert pf == f1 and prev["warnings"] == a1["warnings"]
                if k in assist_rate:
                    rr = assist_rate[k]
                    assert tuple(rr["candidate"]) == v1 and tuple(rr["control"]) == pv and pv[:3] == v1[:3] and pv[5] == v1[5]
                    assert all(z == 0 for z in rr["center_error"])
                    maximum = max(max(abs(v) for v in ref["residual"][:2]) * 3600 for ref in rr["references"])
                    assert maximum < 0.001
                    worst["assist_rate_arcsec_day"] = max(worst["assist_rate_arcsec_day"], maximum)
                    count["assist_rate"] += 1
                else:
                    assert prev == a1 and v0[3:] == v1[3:]
                count["assist_position"] += 1
    assert seen == expected and count["changed"] == 1350 and count["native_node"] == 102 and count["assist_position"] == 1064 and count["assist_rate"] == 112
    count["rotation"] = count["changed"] - len(seen)
    assert count["rotation"] == 184
    result = dict(
        status="scientifically_attributed",
        scope="exact full data-v4 capture, differential model-relative checks; not physical uncertainty or release approval",
        calls=rotation["count"],
        counts=dict(count),
        max_residuals=dict(worst),
        inputs=inputs,
        captured_wheel=bh["build"]["wheel"],
        replayed_candidate_wheel=route_packets["candidate"]["build"]["wheel"],
    )
    with args.output.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2, allow_nan=False)
    print(json.dumps({k: v for k, v in result.items() if k != "inputs"}))


if __name__ == "__main__":
    main()
