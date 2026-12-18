#!/bin/sh
# Builds the core with the driver under AddressSanitizer + UBSan (which includes LeakSanitizer on Linux), runs it,
# and runs the same driver under valgrind when it is installed. Run from the repository root on Linux or WSL.
set -eu
src=src/hht/_c
out=${TMPDIR:-/tmp}/hht-sanitize
mkdir -p "$out"
cc=${CC:-gcc}
flags="-std=c99 -g -O1 -Wall -Wextra -Werror -ffp-contract=off -I$src"

$cc $flags -fsanitize=address,undefined -fno-sanitize-recover=undefined -fno-omit-frame-pointer \
    $src/*.c tests/c/driver*.c -o "$out/driver-asan" -lm
ASAN_OPTIONS=detect_leaks=1:abort_on_error=0 "$out/driver-asan"

if command -v valgrind >/dev/null 2>&1; then
    $cc $flags $src/*.c tests/c/driver*.c -o "$out/driver-plain" -lm
    valgrind --leak-check=full --error-exitcode=2 -q "$out/driver-plain"
else
    echo "valgrind is not installed; skipped"
fi
