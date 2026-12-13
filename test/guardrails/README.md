# Guardrails

Deterministic checks that hold for every change, whoever or whatever wrote it. One entry point:

```sh
just check   # lint + unit tests + header test
just lint    # format-check, internal-access, tidy — needs `cmake` configure only
just format  # fix formatting of the lines you changed
```

Tools are pinned through `uvx` (`clang-format==23.1.5`, `clang-tidy==23.1.6`), so every machine agrees. Requires `just`, `uv`, `cmake`, and a C++20 compiler.

Run `just check` before pushing. In CI, `.github/workflows/guardrails.yml` runs each check as its own job (format, public-interface tests, tidy, header test); unit tests run in `ci_linux.yml`.

## Checks

| Check | Recipe | Fails when |
| --- | --- | --- |
| Formatting | `format-check` | a changed line deviates from `.clang-format` |
| Naming | `tidy` | a changed line declares a name outside the conventions below |
| Bug patterns | `tidy` | a changed line hits `bugprone-*` or `modernize-*` |
| Public-interface tests | `internal-access` | a unit test reaches `detail::` or `::_name` without an allowlist entry, or an entry is stale |
| Warnings | `test` | the build emits a warning (`-Werror`) |
| Behaviour | `test` | a unit test fails |
| Self-contained headers | `header-test` | a public header does not compile on its own or lacks a guard |

Every check was proven to fail on a planted violation before it was trusted.

## Changed lines only

`format-check` and `tidy` look only at lines changed against the merge base with `GUARDRAILS_BASE` (default `origin/master`). Most existing files predate `.clang-format`; reformatting them all would bury real changes. Code gets compliant when it is touched. A wholesale reformat belongs in its own PR, listed in `.git-blame-ignore-revs`.

## Naming

snake_case for everything. On top of that:

- a leading `_` marks an implementation detail (`_cpo`, `_impl`, `_data`);
- type template parameters end in `_t`; parameter packs may be called `types`;
- `1xN` / `NxN` name score-model shapes;
- gtest's `SetUp`, `TearDown`, `GetParam`, `TestBody` are exempt.

Disabled `clang-tidy` checks each name the project idiom they conflict with, in `.clang-tidy`.

## Testing the public interface

Unit tests exercise what users of the library can call. `internal_access_allowlist.txt` lists the files that may reach implementation details, each with a reason. Stale entries fail the check, so the list can only shrink.

## Known gaps

- **No clang build.** clang rejects the library (missing `template` disambiguators, assignments through const return values). `tidy_changed_lines.sh` therefore ignores clang compile errors and fails only on `clang-tidy` findings. Fixing these would add a second compiler to CI.
- **Headers are not self-contained.** `just header-test`, and so `just check`, fails today (e.g. `size_t` and `std::invoke` used without their includes). Fixing the headers is a separate PR.
- **Findings in existing code.** `tidy` flags these on untouched lines; they look like real bugs:
  - `bugprone-move-forwarding-reference` — `std::move` on forwarding references in `dp_matrix.hpp`, `dp_matrix_block.hpp`, `dp_matrix_column.hpp`;
  - `bugprone-use-after-move` — `dp_matrix_local.hpp`;
  - `bugprone-return-const-ref-from-parameter` — the `tracker_*` classes.
