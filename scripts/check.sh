#!/usr/bin/env bash
# Single entry point for every PULSAR quality gate, locally and in CI.
#
#   scripts/check.sh            # = fast: fmt lint loc test (pre-push, seconds when warm)
#   scripts/check.sh full       # fast + doctest docs shear typos deny meta (before PR / merge)
#   scripts/check.sh lint test  # any subset of steps, in order
set -euo pipefail
cd "$(dirname "$0")/.."

MAX_FILE_LINES=700 # Hard 700-LOC rule per file (opt out only with `// loc-allow: <reason>` in first 5 lines).

need() {
  if [[ $1 == cargo-* ]]; then cargo "${1#cargo-}" --version >/dev/null 2>&1 && return; fi
  command -v "$1" >/dev/null 2>&1 && return
  echo "missing tool '$1': cargo install --locked $2" >&2
  exit 127
}

step_fmt() { cargo fmt --all --check; }
step_lint() { cargo lint; }
step_docs() { RUSTDOCFLAGS="-D warnings" cargo docs; }
step_doctest() { cargo test --workspace --all-features --locked --doc; }
step_test() { need cargo-nextest cargo-nextest; cargo t; }
step_shear() { need cargo-shear cargo-shear; cargo shear; }
step_typos() { need typos typos-cli; typos; }
step_deny() { need cargo-deny cargo-deny; cargo deny check; }
step_cov() {
  need cargo-llvm-cov cargo-llvm-cov
  cargo llvm-cov --workspace --all-features --locked --summary-only --fail-under-lines 90
  rm -rf target/llvm-cov-target
}

step_loc() {
  local bad=0 f n
  while IFS= read -r f; do
    [[ -f $f ]] || continue
    n=$(wc -l <"$f")
    if ((n > MAX_FILE_LINES)) && ! head -n 5 "$f" | grep -q 'loc-allow:'; then
      echo "$f: $n lines (max $MAX_FILE_LINES) — split module or add '// loc-allow: <reason>'" >&2
      bad=1
    fi
  done < <(git ls-files --cached --others --exclude-standard -- '*.rs')
  return "$bad"
}

step_meta() {
  local cargo_ver cff_ver cargo_lic cff_lic bad=0
  cargo_ver=$(awk '/^\[workspace\.package\]/{f=1;next} /^\[/{f=0} f && /^version[[:space:]]*=/{gsub(/.*=[[:space:]]*"|".*/, ""); print; exit}' Cargo.toml)
  cff_ver=$(awk '/^version:[[:space:]]*/{sub(/^version:[[:space:]]*/, ""); gsub(/["'\''[:space:]]/, ""); print; exit}' CITATION.cff)
  if [[ -z $cargo_ver || $cargo_ver != "$cff_ver" ]]; then
    echo "version mismatch: Cargo.toml ($cargo_ver) != CITATION.cff ($cff_ver)" >&2
    bad=1
  fi
  if ! grep -q "releases/tag/v${cargo_ver}" README.md; then
    echo "version mismatch: README.md release badge does not reference v${cargo_ver}" >&2
    bad=1
  fi
  cargo_lic=$(awk '/^\[workspace\.package\]/{f=1;next} /^\[/{f=0} f && /^license[[:space:]]*=/{gsub(/.*=[[:space:]]*"|".*/, ""); print; exit}' Cargo.toml)
  cff_lic=$(awk '/^license:[[:space:]]*/{sub(/^license:[[:space:]]*/, ""); gsub(/["'\''[:space:]]/, ""); print; exit}' CITATION.cff)
  if [[ $cargo_lic != "MIT" || $cff_lic != "MIT" ]]; then
    echo "license mismatch: Cargo.toml ($cargo_lic) / CITATION.cff ($cff_lic) must both be MIT" >&2
    bad=1
  fi
  if [[ ! -f LICENSE ]]; then
    echo "missing required license file: LICENSE" >&2
    bad=1
  fi
  for f in LICENSE-MIT LICENSE-APACHE; do
    if [[ -e $f ]]; then
      echo "unexpected legacy license file: $f (use single root LICENSE)" >&2
      bad=1
    fi
  done
  local leak_pat='(/home/[a-zA-Z0-9._-]+/|/Users/[a-zA-Z0-9._-]+/|/data/cephfs-[0-9]+/|ghp_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,}|AKIA[0-9A-Z]{16}|-----BEGIN [A-Z ]*PRIVATE KEY-----|sk-(ant|proj)-[A-Za-z0-9_-]{20,}|AIzaSy[A-Za-z0-9_-]{20,})'
  if git grep -nE "$leak_pat" -- ':!scripts/check.sh' ':!AGENTS.md' >&2; then
    echo "privacy/secret hygiene violation in tracked files (see AGENTS.md Hard Rule 6)" >&2
    bad=1
  fi
  return "$bad"
}

steps=("$@")
case "${1:-fast}" in
  fast) (($# <= 1)) || { echo "use 'fast' alone" >&2; exit 2; }; steps=(fmt lint loc test) ;;
  full) (($# <= 1)) || { echo "use 'full' alone" >&2; exit 2; }; steps=(fmt lint loc test doctest docs shear typos deny meta) ;;
esac

for s in "${steps[@]}"; do
  declare -F "step_$s" >/dev/null || { echo "unknown step '$s'" >&2; exit 2; }
  echo "==> $s"
  start=$SECONDS
  "step_$s"
  echo "    ok ($((SECONDS - start))s)"
done
