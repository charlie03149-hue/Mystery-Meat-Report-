#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
out="$root/results/all_sequences.fasta"
: > "$out"
while IFS= read -r -d '' file; do
  outlet="$(basename "$(dirname "$file")")"
  awk -v outlet="$outlet" '/^>/ { print ">" substr($0,2) "|" outlet; next } { print }' "$file" >> "$out"
done < <(find "$root/data/sequences_by_outlet" -type f -name '*.fasta' -print0 | sort -z)
printf 'Wrote %s sequences to %s\n' "$(grep -c '^>' "$out")" "$out"
