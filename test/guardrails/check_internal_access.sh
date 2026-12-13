#!/usr/bin/env bash
# Fails if a unit test reaches implementation details (`detail::` or a `::_name`) without an entry in
# internal_access_allowlist.txt, or if an entry no longer needs to be there.
set -euo pipefail

cd "$(git rev-parse --show-toplevel)"
allowlist=test/guardrails/internal_access_allowlist.txt
pattern='(\bdetail::|::_[a-z])'

allowed=$(grep -vE '^\s*(#|$)' "$allowlist" | awk '{print $1}' | sort -u)
using=$(git ls-files 'test/unit/*.cpp' 'test/unit/*.hpp' | xargs grep -lE "$pattern" | sort -u || true)

status=0
for file in $(comm -13 <(echo "$allowed") <(echo "$using")); do
    echo "error: $file reaches implementation details; test the public interface or add it to $allowlist with a reason:"
    grep -nE "$pattern" "$file" | sed 's/^/    /'
    status=1
done
for file in $(comm -23 <(echo "$allowed") <(echo "$using")); do
    echo "error: $file is in $allowlist but no longer reaches implementation details; remove the entry."
    status=1
done
[ "$status" -eq 0 ] && echo "internal access: $(echo "$using" | grep -c .) allow-listed test(s), no new ones."
exit "$status"
