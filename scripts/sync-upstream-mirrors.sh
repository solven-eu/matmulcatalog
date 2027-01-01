#!/usr/bin/env bash
# Keep the solven-eu mirror forks able to serve every Upstream(...) pin in the catalog.
#
# Large schemes (a dimension above a repository's explicit-import cap) are not committed
# here: their stub's lineage atom pins {repo, commit, path, sha256} (eu.solven.matmul.io.UpstreamPin)
# and replay fetches the file from the origin, else from the fork solven-eu/<name>. This
# script is what makes the fallback real. The only write is a tag: the fork's branches are
# never synced (nothing reads them — replay fetches by commit), so an origin force-push or
# deletion can never propagate into our copy.
#
#   1. for every pinned commit, a tag pin-<sha12> on the fork. A fork only keeps the commits
#      its own refs reach: a commit pushed upstream after the fork was made lives in the
#      shared fork-network storage only, and is lost (garbage-collected) if the origin is
#      deleted and nothing in our fork points to it;
#   2. when a tag is new (a commit pinned for the first time), ask Software Heritage to
#      archive the origin — a third copy, outside GitHub;
#   3. check every pinned commit is reachable on the origin and on the fork, and say which
#      pins are down to a single copy.
#
# Tagging needs MIRROR_TOKEN (contents:write on the forks; GITHUB_TOKEN cannot write to
# other repositories); without it, steps 1–2 are skipped with a warning and step 3 still runs. Run locally with your own gh login, or from
# .github/workflows/sync-reference-catalogs.yml.
#
#   scripts/sync-upstream-mirrors.sh [schemes-root]
set -uo pipefail

ROOT="${1:-src/main/resources/catalog/schemes}"
# The registry of upstream repositories (single source of truth, also read by UpstreamPin.mirrorOf):
# the mirror fork of a registered origin is its "mirror" field; an unregistered origin falls back to
# $MIRROR_ORG/<name>.
REGISTRY="$(cd "$(dirname "$0")/.." && pwd)/references/catalogs/upstream-repositories.json"
MIRROR_ORG=$(jq -r .mirrorOrg "$REGISTRY")
WRITE=1
if [ -n "${MIRROR_TOKEN:-}" ]; then
  export GH_TOKEN="$MIRROR_TOKEN"
elif [ -n "${CI:-}" ]; then
  echo "::warning title=upstream mirrors::MIRROR_TOKEN not set — forks not synced or tagged (checks only)"
  WRITE=0
fi

# repo commit, one pair per line, from every pinned atom in the catalog.
pins=$(grep -rhoE 'Upstream\(repo=[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+,class=[A-Z0-9]+,commit=([0-9a-f]{64}|[0-9a-f]{40})' "$ROOT" \
  | sed -E 's/^Upstream\(repo=([^,]+),class=[A-Z0-9]+,commit=([0-9a-f]{64}|[0-9a-f]{40})$/\1 \2/' | sort -u)
if [ -z "$pins" ]; then
  echo "no Upstream(...) pins under $ROOT"; exit 0
fi
echo "$(echo "$pins" | wc -l | tr -d ' ') pinned (repo, commit) pair(s)"

reachable() { # repo sha → 0 if the commit exists there
  gh api "repos/$1/commits/$2" --jq .sha >/dev/null 2>&1
}

single_copy=0; missing=0
for repo in $(echo "$pins" | cut -d' ' -f1 | sort -u); do
  mirror=$(jq -r --arg r "$repo" '[.repositories[] | select(.repo == $r) | .mirror][0] // empty' "$REGISTRY")
  if [ -z "$mirror" ]; then
    echo "::warning title=upstream repo not registered::$repo is pinned but absent from $REGISTRY"
    mirror="$MIRROR_ORG/${repo#*/}"
  fi
  echo "=== $repo → $mirror ==="
  if ! gh repo view "$mirror" --json name >/dev/null 2>&1; then
    echo "::warning title=upstream mirror missing::$mirror does not exist — fork $repo into $MIRROR_ORG"
  fi
  for sha in $(echo "$pins" | awk -v r="$repo" '$1 == r {print $2}'); do
    tag="pin-${sha:0:12}"
    if [ "$WRITE" = 1 ] && ! gh api "repos/$mirror/git/refs/tags/$tag" >/dev/null 2>&1; then
      if gh api "repos/$mirror/git/refs" -f ref="refs/tags/$tag" -f sha="$sha" >/dev/null 2>&1; then
        echo "tagged $mirror $tag"
        # New pinned version: archive the origin at Software Heritage too (anonymous API, best effort).
        curl -fsS -X POST "https://archive.softwareheritage.org/api/1/origin/save/git/url/https://github.com/$repo/" \
          >/dev/null 2>&1 && echo "  Software Heritage save requested for $repo" \
          || echo "  (Software Heritage save request failed — retried when the next pin lands)"
      else
        echo "::warning title=upstream pin not tagged::$mirror cannot tag $sha (commit not in the fork network?)"
      fi
    fi
    o=0; m=0
    reachable "$repo" "$sha" && o=1
    reachable "$mirror" "$sha" && m=1
    if [ $o = 0 ] && [ $m = 0 ]; then
      echo "::error title=upstream pin lost::$repo@$sha is reachable neither on the origin nor on $mirror"
      missing=$((missing + 1))
    elif [ $o = 0 ] || [ $m = 0 ]; then
      echo "::warning title=upstream pin single copy::$repo@$sha origin=$o mirror=$m"
      single_copy=$((single_copy + 1))
    fi
  done
done
echo "pins on a single copy: $single_copy, lost: $missing"
[ "$missing" -eq 0 ]
