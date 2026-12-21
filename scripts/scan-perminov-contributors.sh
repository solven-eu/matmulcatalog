#!/usr/bin/env bash
# Find people who contribute schemes through Perminov's FastMatrixMultiplication, and flag the ones
# this catalog does not know yet (user request, 2026-12-16: avecvu/matmul-integer-schemes was found
# through Perminov's issue #29, not through any channel of ours).
#
# Three signals, each compared with our registries:
#   1. Perminov's schemes/known/<sub> folders      vs PerminovKnownAttribution.MAPPED_SUBTREES
#      (an unmapped folder is NOT imported at all: the importer only warns);
#   2. GitHub repositories linked from his issues and pull requests
#                                                  vs references/catalogs/upstream-repositories.json
#                                                     (registered repositories and origins);
#   3. the authors of those issues and pull requests, for a human to read.
#
# Read-only. Needs `gh` (authenticated). Exit code 1 when something is unknown, so the sync can surface it.
#
#   scripts/scan-perminov-contributors.sh
set -euo pipefail

UPSTREAM=dronperminov/FastMatrixMultiplication
ROOT=$(cd "$(dirname "$0")/.." && pwd)
REGISTRY="$ROOT/references/catalogs/upstream-repositories.json"
# Every repository the registry scans or credits as an origin, one per line.
REGISTERED=$(jq -r '.repositories[] | .repo, (.origin // empty)' "$REGISTRY" | sort -u)
MAPPING="$ROOT/src/main/java/eu/solven/matmul/catalog/PerminovKnownAttribution.java"
unknown=0
# Linked repositories reviewed and known to hold no scheme files (code, tools): not sources.
NOT_SOURCES=" elder-plinius/V3R1T4S mizopl/V3R1T4S "

echo "== 1. schemes/known/<sub> folders not mapped by PerminovKnownAttribution"
for sub in $(gh api "repos/$UPSTREAM/contents/schemes/known" --jq '.[] | select(.type == "dir") | .name'); do
	if ! grep -q "\"$sub\"" "$MAPPING"; then
		echo "  UNMAPPED  known/$sub ($(gh api "repos/$UPSTREAM/git/trees/master:schemes/known/$sub?recursive=1" \
			--jq '[.tree[] | select(.type == "blob")] | length') files)"
		unknown=1
	fi
done

echo "== 2. repositories linked from issues and pull requests, not registered in upstream-repositories.json"
numbers=$(gh api "repos/$UPSTREAM/issues?state=all&per_page=100" --paginate --jq '.[].number')
for n in $numbers; do
	gh api "repos/$UPSTREAM/issues/$n" --jq '(.body // "")' \
		| grep -oE 'github\.com/[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+' | sed -E 's/\.git$//' | sed "s|^|#$n |" || true
done | grep -v "$UPSTREAM" | sort -u -k2 > "${TMPDIR:-/tmp}/perminov-links.$$"
while read -r issue url; do
	repo=${url#github.com/}
	# A gist id is 32 hex characters: a gist, not a repository.
	if [[ ${repo#*/} =~ ^[0-9a-f]{32}$ ]]; then
		echo "  gist      $url ($issue)"
	elif [[ $NOT_SOURCES == *" $repo "* ]] || grep -qixF "$repo" <<<"$REGISTERED"; then
		: # registered
	else
		echo "  UNKNOWN   $url ($issue)"
		unknown=1
	fi
done < "${TMPDIR:-/tmp}/perminov-links.$$"
rm -f "${TMPDIR:-/tmp}/perminov-links.$$"

echo "== 3. issue and pull-request authors (newest first)"
gh api "repos/$UPSTREAM/issues?state=all&per_page=100" --paginate \
	--jq '.[] | "  \(.created_at[:10]) @\(.user.login) #\(.number) \(if .pull_request then "PR" else "issue" end): \(.title)"' \
	| sort -r

exit $unknown
