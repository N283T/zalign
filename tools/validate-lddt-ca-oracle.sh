#!/bin/sh
# Compare lDDT-Cα with OpenStructure 2.11.1 in a temporary pinned pixi env.
set -eu

if [ "$#" -ne 2 ]; then
    echo "usage: $0 REFERENCE.{pdb,cif[.gz]} MOBILE.{pdb,cif[.gz]}" >&2
    exit 2
fi
command -v pixi >/dev/null 2>&1 || { echo "pixi is required" >&2; exit 1; }
reference=$1
mobile=$2
root=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
zalign=${ZALIGN_BIN:-"$root/zig-out/bin/zalign"}
work=$(mktemp -d "${TMPDIR:-/tmp}/zalign-lddt-oracle.XXXXXX")
trap 'rm -rf "$work"' EXIT HUP INT TERM

if [ ! -x "$zalign" ]; then
    (cd "$root" && zig build -Doptimize=ReleaseFast)
fi
cp "$root/tools/oracles/openstructure/pixi.toml" "$root/tools/oracles/openstructure/pixi.lock" "$work/"
"$zalign" --output "$work/reference.pdb" "$reference" "$reference" >/dev/null
"$zalign" --output "$work/mobile.pdb" "$mobile" "$mobile" >/dev/null
"$zalign" --missing skip --report lddt-ca --json "$reference" "$mobile" >"$work/zalign.json"
pixi run --locked --manifest-path "$work/pixi.toml" lddt -c -x -r 15 -i 0 -v 0 "$work/mobile.pdb" "$work/reference.pdb" >"$work/openstructure.txt"

python3 - "$work/zalign.json" "$work/openstructure.txt" <<'PY'
import json, re, sys
z = json.load(open(sys.argv[1], encoding="utf-8"))
text = open(sys.argv[2], encoding="utf-8").read()
m = re.search(r"\((\d+) conserved distances out of (\d+) checked, over 4 thresholds\)", text)
if not m:
    raise SystemExit("could not parse OpenStructure lDDT counts")
conserved, checked = map(int, m.groups())
oracle = conserved / checked
print(f"zalign/OpenStructure lDDT-Ca: {z['lddt_ca']:.9f} / {oracle:.9f}")
print(f"reference pairs: {z['lddt_ca_reference_pairs']} ({checked} threshold tests)")
if checked != 4 * z["lddt_ca_reference_pairs"] or abs(z["lddt_ca"] - oracle) > 5e-10:
    raise SystemExit("lDDT-Ca differs from OpenStructure 2.11.1")
PY
