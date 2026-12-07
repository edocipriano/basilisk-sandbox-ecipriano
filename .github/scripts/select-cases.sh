#!/bin/bash
# Selects the cases in run/ and test/ (with a .ref file) which need to
# be run. The cases of test/ which use OpenSMOKE are skipped (OpenSMOKE
# is not available).
#
# As in Basilisk's runtest (which skips a test if the checksum of the
# compiled <case>.s did not change), a case is skipped if it already
# passed with exactly the same inputs: the key of a case is a hash of
# the contents of <case>.c, <case>.ref, all the headers it includes (as
# listed by 'make <case>.s.d', i.e. 'qcc -MD'), the Makefile of its
# directory, the CI scripts, the Basilisk patch (.github/basilisk.patch),
# the Cantera packages, the runner image and the Basilisk
# version. Passed keys are stored as (tiny) GitHub cache entries, so
# that this works across branches.
#
# Environment: BASILISK, BASILISK_INCLUDES, CANTERA_*, STAMP (Basilisk
# version), CANTERA (conda packages), RUNNER (runner image), FORCE
# (non-empty to run everything), GH_TOKEN, GH_REPO.
#
# Prints, for $GITHUB_OUTPUT, the JSON matrices of the cases to run and
# of those which are up to date:
#   cases=[{"dir": ..., "case": ..., "name": ..., "key": ...,
#           "cantera": ..., "gnuplot": ...}, ...]
#   uptodate=[{"dir": ..., "case": ..., "name": ..., "key": ...}, ...]
# where "name" is <dir>/<case> (e.g. run/fixedflux, test/aslam), and the
# keys of test/ are prefixed by pass-test- (pass- for run/).

set -euo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)

passed=$(gh cache list --key pass- --limit 1000 --json key --jq '.[].key' || true)

torun=()
uptodate=()
for dir in run test; do
    cd "$root/$dir"
    common=$( (cat Makefile "$root/.github/scripts/select-cases.sh" \
                   "$root/.github/scripts/setup-env.sh"
               cat "$root/.github/basilisk.patch" 2> /dev/null || true
               echo "$STAMP ${CANTERA:-} ${RUNNER:-}") | sha256sum)
    if test "$dir" = run; then
        prefix=pass-
    else
        prefix=pass-test-
    fi
    for ref in *.ref; do
        c=${ref%.ref}
        if test "$dir" = test && grep -qE '^\s*#\s*include\s*"opensmoke/' "$c.c"; then
            echo "skipped: $dir/$c (OpenSMOKE)" >&2
            continue
        fi
        cantera=false
        if grep -qE '^\s*#\s*include\s*"cantera/' "$c.c"; then
            cantera=true
        fi
        gnuplot=false
        if grep -q 'popen *("gnuplot' "$c.c"; then
            gnuplot=true
        fi
        rm -f "$c.s.d"
        make -s "$c.s.d" >&2 || echo "warning: could not list dependencies of $dir/$c" >&2
        deps=$(tr ' \\' '\n\n' < "$c.s.d" 2> /dev/null | grep -v -e '^$' -e ':$' | sort -u || true)
        hash=$( (echo "$common"
                 sha256sum < "$c.c"
                 sha256sum < "$c.ref"
                 for f in $deps; do
                     if test -f "$f"; then sha256sum < "$f"; fi
                 done) | sha256sum | cut -c1-16)
        key="$prefix$c-$hash"
        name="$dir/$c"
        entry="\"dir\":\"$dir\",\"case\":\"$c\",\"name\":\"$name\",\"key\":\"$key\""
        if test -z "${FORCE:-}" && grep -qx "$key" <<< "$passed"; then
            echo "up to date: $name ($key)" >&2
            uptodate+=("{$entry}")
        else
            echo "to run: $name ($key, $(wc -w <<< "$deps") dependencies, cantera=$cantera, gnuplot=$gnuplot)" >&2
            torun+=("{$entry,\"cantera\":$cantera,\"gnuplot\":$gnuplot}")
        fi
    done
done

(IFS=,; echo "cases=[${torun[*]:-}]"; echo "uptodate=[${uptodate[*]:-}]")
