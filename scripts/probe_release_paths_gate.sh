#!/usr/bin/env bash
# Mutation probe: a fault on a path only taken with debug assertions off passes
# the dev-profile tests and turns the release-path step red (#471).
set -uo pipefail
cd "$(dirname "$0")/.."
SOURCE=crates/algorithms/planar/overlay/src/exact_arc/arrangement.rs
BACKUP="$(mktemp "${TMPDIR:-/tmp}/release-paths.XXXXXX")" || exit 1
fail=0

check() {
  printf '  %-56s' "$1"
  if [ "$2" = "$3" ]; then echo "ok"; else echo "MISS (got=$2 want=$3)"; fail=1; fi
}
verdict() { if "$@" >/dev/null 2>&1; then echo passed; else echo failed; fi; }

cp "$SOURCE" "$BACKUP" || exit 1
restore() { cp "$BACKUP" "$SOURCE"; rm -f "$BACKUP"; }
trap restore EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

# The lone segment's shortcut names its own ring as carrying the piece backwards.
python3 - "$SOURCE" <<'PY' || exit 1
import pathlib
import sys

path = pathlib.Path(sys.argv[1])
text = path.read_text()
good = (
    "            if lone && !cfg!(debug_assertions) {\n"
    "                carriers.push((ring, own, Some(true)));\n"
)
if text.count(good) != 1:
    sys.exit("stale anchor in the overlay's lone-segment shortcut")
path.write_text(text.replace(good, good.replace("Some(true)", "Some(false)")))
PY
check "the dev-profile tests do not see it" \
  "$(verdict cargo nextest run -p axiolid-overlay --all-features --test arrangement)" passed
check "the release-path step does" \
  "$(verdict python3 scripts/test-release-paths.py -p axiolid-overlay --test arrangement)" failed
restore
trap - EXIT
check "and passes once restored" \
  "$(verdict python3 scripts/test-release-paths.py -p axiolid-overlay --test arrangement)" passed
exit "$fail"
