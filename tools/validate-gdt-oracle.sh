#!/bin/sh
# Compare optimized GDT-TS/GDT-HA with the pinned official TMscore.cpp.
set -eu

if [ "$#" -ne 2 ]; then
    echo "usage: $0 REFERENCE.{pdb,cif[.gz]} MOBILE.{pdb,cif[.gz]}" >&2
    exit 2
fi

reference=$1
mobile=$2
root=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
zalign=${ZALIGN_BIN:-"$root/zig-out/bin/zalign"}
expected_sha=02d24a35857b1076a432e97c4d63cad7993ac2cc6585a1b85a7c33031c84f8b1
work=$(mktemp -d "${TMPDIR:-/tmp}/zalign-gdt-oracle.XXXXXX")
trap 'rm -rf "$work"' EXIT HUP INT TERM

if [ ! -x "$zalign" ]; then
    (cd "$root" && zig build -Doptimize=ReleaseFast)
fi

curl -fsSL https://zhanggroup.org/TM-score/TMscore.cpp -o "$work/TMscore.cpp"
if command -v sha256sum >/dev/null 2>&1; then
    actual_sha=$(sha256sum "$work/TMscore.cpp" | awk '{print $1}')
else
    actual_sha=$(shasum -a 256 "$work/TMscore.cpp" | awk '{print $1}')
fi
if [ "$actual_sha" != "$expected_sha" ]; then
    echo "TMscore.cpp checksum changed: expected $expected_sha, got $actual_sha" >&2
    exit 1
fi
"${CXX:-c++}" -O3 -ffast-math -w -o "$work/TMscore" "$work/TMscore.cpp"

# Official TMscore does not read gzip and has narrower mmCIF support. A rigid
# self-fit uses zalign's tested parser/writer to make equivalent temporary PDBs.
"$zalign" --output "$work/reference.pdb" "$reference" "$reference" >/dev/null
"$zalign" --output "$work/mobile.pdb" "$mobile" "$mobile" >/dev/null
"$zalign" --missing skip --report gdt --json "$reference" "$mobile" >"$work/zalign.json"
"$work/TMscore" "$work/mobile.pdb" "$work/reference.pdb" >"$work/tmscore.txt"

python3 - "$work/zalign.json" "$work/tmscore.txt" <<'PY'
import json, re, sys
z = json.load(open(sys.argv[1], encoding="utf-8"))
text = open(sys.argv[2], encoding="utf-8").read()
ts = re.search(r"GDT-TS-score=\s*([0-9.]+).*?%(?:\(d<1\))=([0-9.]+).*?=([0-9.]+).*?=([0-9.]+).*?=([0-9.]+)", text)
ha = re.search(r"GDT-HA-score=\s*([0-9.]+).*?%(?:\(d<0\.5\))=([0-9.]+).*?=([0-9.]+).*?=([0-9.]+).*?=([0-9.]+)", text)
if not ts or not ha:
    raise SystemExit("could not parse official TMscore GDT output")
expected = [float(x) for x in (ha.group(2), ts.group(2), ts.group(3), ts.group(4), ts.group(5))]
observed = z["gdt_cutoff_fractions"]
got = [observed[k] for k in ("0.5", "1", "2", "4", "8")]
print(f"zalign/TMscore GDT-TS: {z['gdt_ts']:.9f} / {float(ts.group(1)):.4f}")
print(f"zalign/TMscore GDT-HA: {z['gdt_ha']:.9f} / {float(ha.group(1)):.4f}")
if max(abs(a-b) for a,b in zip(got, expected)) > 5e-5:
    raise SystemExit("GDT cutoff fractions differ from four-decimal oracle output")
if abs(z["gdt_ts"]-float(ts.group(1))) > 5e-5 or abs(z["gdt_ha"]-float(ha.group(1))) > 5e-5:
    raise SystemExit("GDT aggregate differs from four-decimal oracle output")
PY
