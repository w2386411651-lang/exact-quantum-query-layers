"""Replay the compressed solver without writing to the data directory."""
import argparse
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fast
import check


def replay(start, stop):
    archive = check.audit()
    if archive["rows"][-1][0] < stop:
        raise ValueError("missing reference data")
    fields = archive["columns"]
    totals = {name: 0 for name in fields[1:]}
    for m in range(start, stop + 1):
        # No calls to fast.main. fast.run does not consume any reference data.
        actual = json.loads(json.dumps(fast.run(m)))
        expected = json.loads((HERE / f"m{m:02}.json").read_bytes())
        if "first" in expected:
            del expected["first"]
            expected["sparse"] = [r[:6] + r[7:] for r in expected["sparse"] if r[7]]
        if expected != actual:
            raise ArithmeticError(("compressed replay mismatch", m))
        for key in totals:
            totals[key] += actual[key]
    return dict(verified=True, start=start, stop=stop, totals=totals, all_gdj=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start", type=int, default=3)
    parser.add_argument("--stop", type=int, default=20)
    args = parser.parse_args()
    if not 3 <= args.start <= args.stop <= 20:
        parser.error("require 3 <= start <= stop <= 20")
    print(json.dumps(replay(args.start, args.stop)))
