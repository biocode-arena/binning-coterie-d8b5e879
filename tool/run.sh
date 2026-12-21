#!/usr/bin/env bash
# Usage: run.sh <contigs.fna> <depth.tsv> <bams_manifest|-> <out.tsv> <threads>
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
[ -x "$here/build/coterie" ] || "$here/build.sh" >&2
exec "$here/build/coterie" "$@"
