#!/bin/bash
# fetch_one.sh <url> <md5> <dest_dir>: download one file and verify its md5.
# ENA transfers from LS6 are often cut short, so a partial file is resumed (wget -c) and a file
# whose md5 is wrong is deleted and fetched again, up to 4 attempts. A file that still fails is
# reported on stderr and the script exits 1; nothing unverified is ever moved into place.
set -uo pipefail
url=$1; md5=$2; dir=$3
name=$(basename "$url"); dest=$dir/$name
if [ -s "$dest" ] && [ "$(md5sum "$dest" | cut -d' ' -f1)" = "$md5" ]; then
    echo "have $name"; exit 0
fi
for attempt in 1 2 3 4; do
    if ! wget -q -c --tries=10 --waitretry=20 --timeout=60 --read-timeout=120 -O "$dest.tmp" "$url"; then
        echo "WGET FAILED $name (attempt $attempt, $(stat -c %s "$dest.tmp" 2>/dev/null || echo 0) bytes so far)" >&2
        sleep 30; continue
    fi
    got=$(md5sum "$dest.tmp" | cut -d' ' -f1)
    if [ "$got" = "$md5" ]; then
        mv "$dest.tmp" "$dest"; echo "ok   $name (attempt $attempt)"; exit 0
    fi
    echo "MD5 MISMATCH $name (attempt $attempt): expected $md5 got $got" >&2
    rm -f "$dest.tmp"
done
echo "GAVE UP $name" >&2
exit 1
