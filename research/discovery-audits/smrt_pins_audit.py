"""Discovery audit of the Clark 2026 (SMRT) pins written on 2027-01-01 by ImportUpstreamSchemeRepos --pin-large.

usage: python3 smrt_pins_audit.py <schemes_worktree> <newfiles.txt> <snapdir> <out.tsv>

For each new stub (a pin on lclarko/smrt-fmm-schemes): the date its pinned path first appears in the origin's history
(GitHub commits API, oldest commit touching the path), then Perminov's schemes/status.json at the last commit before
that date. Rank verdict (CLAUDE.md "Distinguish discoveries from re-discoveries"): the file is a ternary (ZT) scheme,
valid over Z; `true` iff its rank is strictly below status.json's Z/ZT rank of that format then, else `false` with
`attribution_for_rank` = the status.json entry (its `source`) that held a Z/ZT scheme at a rank at most the file's.
The addition count is reported in the note, not judged (`discovery` is about the rank): status.json's `complexity` is
the plain count (`_cn`); a reduced program's count is the `_cr<N>` of its `source` or `duplicates` file names, so the
fewest then listed at that rank is the minimum of both. Smrt's own earlier programs (Perminov's known/smrt-fmm-schemes
mirror) are left out of the attribution. Network reads go through `gh api` and are cached under <snapdir>.
"""
import json, os, re, subprocess, sys

wt, newlist, snap, out = sys.argv[1:5]
ORIGIN = 'lclarko/smrt-fmm-schemes'
PERMINOV = 'dronperminov/FastMatrixMultiplication'


def gh(path, cache):
    f = os.path.join(snap, cache)
    if not os.path.exists(f):
        data = subprocess.run(['gh', 'api', path], check=True, capture_output=True).stdout
        with open(f, 'wb') as o:
            o.write(data)
    with open(f, 'rb') as i:
        return json.loads(i.read())


def first_commit(path):
    commits = gh(f'repos/{ORIGIN}/commits?path={path}&per_page=100', 'origin-' + path.replace('/', '__') + '.json')
    c = commits[-1]
    return c['sha'], c['commit']['committer']['date']


def status_before(date):
    c = gh(f'repos/{PERMINOV}/commits?path=schemes/status.json&until={date}&per_page=1', 'status-commit-' + date + '.json')[0]
    sha = c['sha']
    f = os.path.join(snap, 'status-' + sha + '.json')
    if not os.path.exists(f):
        subprocess.run(['curl', '-fsS', '-o', f,
                        f'https://raw.githubusercontent.com/{PERMINOV}/{sha}/schemes/status.json'], check=True)
    with open(f) as i:
        return sha, c['commit']['committer']['date'], json.load(i)


rows = []
for rel in open(newlist):
    rel = rel.strip()
    if not rel:
        continue
    d = json.load(open(os.path.join(wt, rel)))
    path = d['original_source_path']
    n = d['n']
    r = d['m']
    adds = d['min_additions']
    sha, date = first_commit(path)
    ssha, sdate, status = status_before(date)
    key = 'x'.join(str(x) for x in sorted(n))
    e = status.get(key, {})
    ranks = e.get('ranks', {})
    prior = min([ranks[k] for k in ('ZT', 'Z') if k in ranks] or [10 ** 9])
    def adds_of(s):
        names = [s.get('source', '')] + list(s.get('duplicates', []))
        counts = [int(m.group(1)) for x in names for m in [re.search(r'_cr(\d+)', x)] if m]
        if isinstance(s.get('complexity'), int):
            counts.append(s['complexity'])
        return min(counts) if counts else 10 ** 9
    listed = [s for k in ('ZT', 'Z') for s in e.get('schemes', {}).get(k, [])]
    holders = [s for s in listed if s['rank'] <= r and 'known/smrt-fmm-schemes/' not in s.get('source', '')]
    holders.sort(key=lambda s: (s['rank'], adds_of(s)))
    same_rank = [adds_of(s) for s in listed if s['rank'] == r and adds_of(s) < 10 ** 9]
    best_add = min(same_rank) if same_rank else None
    ctx = (f"Audit 2027-01-01: the pinned path first appears in {ORIGIN} at {sha[:12]} ({date[:10]}); Perminov's "
           f"status.json at {ssha[:12]} ({sdate[:10]}), the last before it: ZT/Z/Q = "
           f"{ranks.get('ZT', '-')}/{ranks.get('Z', '-')}/{ranks.get('Q', '-')}.")
    add_note = (f" Its program costs {adds} additions; status.json's fewest at rank {r} (ZT/Z) then: "
                + (f"{best_add}." if best_add is not None else "none listed.")
                + (" Fewer than any then listed." if best_add is not None and adds < best_add else ""))
    if r < prior:
        rows.append((rel, 'true', '', ctx + f" Rank {r} is strictly below the prior Z/ZT rank {prior}." + add_note))
    else:
        h = holders[0] if holders else None
        attr = (f"{h['source']} (held in Perminov's FastMatrixMultiplication, status.json at {ssha[:12]}; not "
                f"necessarily the first at this rank)" if h
                else f"Perminov's FastMatrixMultiplication status.json at {ssha[:12]}: Z/ZT rank {prior}")
        rows.append((rel, 'false', attr, ctx + f" Rank {r} does not go below the prior Z/ZT rank {prior}: an "
                                            f"addition-reduced program at a known rank." + add_note))

with open(out, 'w') as o:
    o.write('# Clark 2026 (SMRT) pins of 2027-01-01, audited by research/discovery-audits/smrt_pins_audit.py\n')
    o.write('file\tdiscovery\tattribution_for_rank\tdiscovery_note\n')
    for row in rows:
        o.write('\t'.join(row) + '\n')
print(len(rows), 'rows;', sum(1 for x in rows if x[1] == 'true'), 'true')
