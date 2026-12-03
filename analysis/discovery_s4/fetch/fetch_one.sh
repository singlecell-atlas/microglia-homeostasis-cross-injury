#!/bin/bash
# fetch one file with resume, size check against the server's Content-Length, retrying transient errors (NCBI returns
# intermittent 403s). Usage: fetch_one.sh <out> <url>
out=$1; url=$2
for i in $(seq 1 12); do
  rs=$(curl -sSIL --limit-rate 1525k "$url" 2>/dev/null | tr -d '\r' | awk 'tolower($1)=="content-length:"{s=$2} END{print s}')
  ls_=$(stat -c %s "$out" 2>/dev/null || echo 0)
  if [ -n "$rs" ] && [ "$rs" -gt 0 ] && [ "$ls_" = "$rs" ]; then echo "OK $out $ls_"; exit 0; fi
  if [ -n "$rs" ] && [ "$ls_" -gt "$rs" ]; then rm -f "$out"; fi
  curl -sS -L --fail -C - --limit-rate 1525k -o "$out" "$url" || true
  ls_=$(stat -c %s "$out" 2>/dev/null || echo 0)
  if [ -n "$rs" ] && [ "$ls_" = "$rs" ]; then echo "OK $out $ls_"; exit 0; fi
  sleep $((30 * i))
done
echo "FAIL $out"; exit 1
