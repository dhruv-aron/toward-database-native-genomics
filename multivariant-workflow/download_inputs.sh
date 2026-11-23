#!/usr/bin/env bash
# Restore exactly the 35 recorded public inputs; no analysis or timing is run.
set -euo pipefail
project_root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
destination="../../data"
execute=0
while (($#)); do
  case "$1" in
    --execute) execute=1; shift ;;
    --destination)
      if (($# < 2)); then printf 'Missing --destination directory\n' >&2; exit 2; fi
      destination=$2; shift 2 ;;
    --help|-h)
      printf 'Usage: bash %s [--execute] [--destination WORKFLOW_ROOT]\n' "$0"
      printf 'Default: list the recorded downloads only. --execute downloads and verifies SHA-256.\n'
      exit 0 ;;
    *) printf 'Unknown argument: %s\n' "$1" >&2; exit 2 ;;
  esac
done
manifest="$project_root/downloads.tsv"
if [[ ! -f "$manifest" ]]; then printf 'Missing manifest: %s\n' "$manifest" >&2; exit 1; fi
if ((execute)); then
  command -v curl >/dev/null
  command -v sha256sum >/dev/null
fi
count=0
while IFS=$'\t' read -r relative role sample accession bytes digest official_md5 url; do
  [[ "$relative" == relative_path ]] && continue
  [[ -z "$relative" ]] && continue
  target="$destination/$relative"
  count=$((count+1))
  if ((!execute)); then
    printf '%02d  %s  %s bytes\n    %s\n' "$count" "$relative" "$bytes" "$url"
    continue
  fi
  mkdir -p -- "$(dirname -- "$target")"
  if [[ -f "$target" ]]; then
    printf '%s  %s\n' "$digest" "$target" | sha256sum --check --status || {
      printf 'Existing file has a different SHA-256; preserved: %s\n' "$target" >&2
      exit 1
    }
    printf 'VERIFIED_EXISTING %s\n' "$relative"
    continue
  fi
  partial="$target.part"
  printf 'DOWNLOADING %s\n' "$relative"
  curl --fail --location --retry 4 --connect-timeout 30 --continue-at - \
    --output "$partial" "$url"
  actual_bytes=$(wc -c < "$partial")
  [[ "$actual_bytes" -eq "$bytes" ]] || {
    printf 'Size mismatch; partial file preserved: %s\n' "$partial" >&2; exit 1;
  }
  printf '%s  %s\n' "$digest" "$partial" | sha256sum --check --status || {
    printf 'SHA-256 mismatch; partial file preserved: %s\n' "$partial" >&2; exit 1;
  }
  mv -- "$partial" "$target"
  printf 'VERIFIED_DOWNLOADED %s\n' "$relative"
done < "$manifest"
printf 'Recorded input count: %d.\n' "$count"
if ((!execute)); then printf 'Listing only. Add --execute to download; no files were downloaded.\n'; fi
