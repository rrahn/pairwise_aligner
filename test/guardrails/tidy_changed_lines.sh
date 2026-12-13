#!/usr/bin/env bash
# Runs clang-tidy on the lines changed against a base commit and fails only on findings of the
# checks configured in .clang-tidy.
#
# Usage: tidy_changed_lines.sh <base-commit> <build-dir> <clang-tidy-runner...>
#
# Why not clang-tidy-diff.py:
#   - The library is header-only, so a changed header has no compile command. Headers are analysed
#     through the unit-test translation units that include them.
#   - clang cannot compile the library yet (it relies on gcc leniency), so clang-tidy exits non-zero
#     on every run. gcc stays the compiler that gates the build; this script ignores clang's own
#     compile errors and fails on check findings only. Drop the filter once the library builds with clang.
set -euo pipefail

base=$1
build_dir=$2
shift 2
runner=("$@")

cd "$(git rev-parse --show-toplevel)"

diff=$(git diff -U0 "$base" -- include test/unit)
if [ -z "$diff" ]; then
    echo "tidy: no changed C++ lines."
    exit 0
fi

# {"name": "<path>", "lines": [[first, last], ...]} for every changed .cpp/.hpp file.
line_filter=$(awk '
    /^\+\+\+ b\// { file = substr($0, 7); keep = (file ~ /\.(cpp|hpp)$/); next }
    /^@@/ && keep {
        split($3, range, ",");
        first = substr(range[1], 2); count = (2 in range) ? range[2] : 1;
        if (count == 0) next;
        ranges[file] = ranges[file] sep[file] "[" first "," first + count - 1 "]"; sep[file] = ",";
    }
    END {
        out = "";
        for (f in ranges) { out = out (out == "" ? "" : ",") "{\"name\":\"" f "\",\"lines\":[" ranges[f] "]}" }
        print "[" out "]";
    }' <<< "$diff")

if [ "$line_filter" = "[]" ]; then
    echo "tidy: no changed C++ lines."
    exit 0
fi

changed=$(git diff --name-only "$base" -- include test/unit)
if grep -q '\.hpp$' <<< "$changed"; then
    candidates=$(git ls-files 'test/unit/*_test.cpp')
else
    candidates=$(grep '\.cpp$' <<< "$changed" || true)
fi
sources=()
while IFS= read -r file; do
    [ -n "$file" ] && sources+=("$PWD/$file")
done <<< "$candidates"
if [ "${#sources[@]}" -eq 0 ]; then
    echo "tidy: no translation units to analyse."
    exit 0
fi

echo "tidy: ${#sources[@]} translation unit(s), line filter: $line_filter"
output=$("${runner[@]}" run-clang-tidy.py -quiet -p "$build_dir" -j 0 \
    -line-filter="$line_filter" -extra-arg=-Wno-error -extra-arg=-ferror-limit=0 \
    "${sources[@]}" 2>&1 || true)

findings=$(grep -E '(warning|error): .* \[(bugprone|modernize|readability)-[a-z-]+' <<< "$output" | sort -u || true)
compile_errors=$(grep -c 'clang-diagnostic-error' <<< "$output" || true)

if [ "$compile_errors" -gt 0 ]; then
    echo "tidy: note: ignored $compile_errors clang compile error(s); gcc gates the build."
fi
if [ -n "$findings" ]; then
    echo "$findings"
    exit 1
fi
echo "tidy: no findings on changed lines."
