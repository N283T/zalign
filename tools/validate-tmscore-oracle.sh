#!/bin/sh
# Reproduce a fixed-correspondence TM-score comparison against official USalign.
# Inputs must be compatible single-chain protein structures whose CA residues
# correspond by index as well as by zalign's selected match mode.
set -eu

if [ "$#" -ne 2 ]; then
    echo "usage: $0 REFERENCE.{pdb,cif[.gz]} MOBILE.{pdb,cif[.gz]}" >&2
    exit 2
fi

reference=$1
mobile=$2
root=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
zalign=${ZALIGN_BIN:-"$root/zig-out/bin/zalign"}
expected_sha=5e05ddcd66d7ca7553954b7df94e938fcfbf1a5d94a81edf5b04e80f8d8913f5
work=$(mktemp -d "${TMPDIR:-/tmp}/zalign-tmscore-oracle.XXXXXX")
trap 'rm -rf "$work"' EXIT HUP INT TERM

if [ ! -x "$zalign" ]; then
    (cd "$root" && zig build -Doptimize=ReleaseFast)
fi

curl -fsSL https://zhanggroup.org/US-align/bin/module/USalign.cpp -o "$work/USalign.cpp"
if command -v sha256sum >/dev/null 2>&1; then
    actual_sha=$(sha256sum "$work/USalign.cpp" | awk '{print $1}')
else
    actual_sha=$(shasum -a 256 "$work/USalign.cpp" | awk '{print $1}')
fi
if [ "$actual_sha" != "$expected_sha" ]; then
    echo "USalign.cpp checksum changed: expected $expected_sha, got $actual_sha" >&2
    exit 1
fi

"${CXX:-c++}" -O3 -ffast-math -w -o "$work/USalign" "$work/USalign.cpp"
"$zalign" --fit tm --json "$reference" "$mobile" >"$work/zalign.json"
"$work/USalign" "$mobile" "$reference" -mol prot -ter 2 -TMscore 1 -outfmt -1 >"$work/usalign.txt"

python3 - "$work/zalign.json" "$work/usalign.txt" <<'PY'
import json
import re
import sys

with open(sys.argv[1], encoding="utf-8") as handle:
    zalign = json.load(handle)
with open(sys.argv[2], encoding="utf-8") as handle:
    oracle_text = handle.read()

matches = re.findall(
    r"TM-score=\s*([0-9.]+) \(normalized by length of Structure_2:",
    oracle_text,
)
if not matches:
    raise SystemExit("could not find the reference-normalized USalign TM-score")

oracle = float(matches[-1])
observed = float(zalign["tm_score"])
delta = abs(observed - oracle)
print(f"zalign  TM-score: {observed:.9f}")
print(f"USalign TM-score: {oracle:.5f}")
print(f"absolute delta:   {delta:.9g}")
if delta > 5e-5:
    raise SystemExit("TM-score differs from the five-decimal oracle output")
PY
