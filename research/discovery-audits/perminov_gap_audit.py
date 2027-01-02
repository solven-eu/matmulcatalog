"""Discovery audit of the Perminov pins of the 2027-01-02 gap pass (branch perminov-gap-2027-01): the
schemes/results/ files Perminov posted on 2026-12-29 in his dimension/rank layout, which the importer
could not read, and the two ternary known/tensor files (his FMM-Lille mirror) no channel listed.

usage: python3 -I perminov_gap_audit.py <schemes_worktree> <fmm-lille-catalog.json> <snapdir> <out.tsv>

Verdict per file (CLAUDE.md "Distinguish discoveries from re-discoveries"), in the file's class (a ZT file
compares with ZT ranks, a Q file with every char-0 rank):
  - results/ file: dated by the first upstream commit touching its path. false when Perminov's status.json
    at that commit's parent already lists a rank at most the file's, or FMM-Lille's digest does, or another
    source in today's status.json does; true otherwise.
  - known/tensor file: FMM-Lille's Maple dump re-hosted by Perminov, never his discovery: false, the rank
    credited to the construction FMM-Lille's page states at that rank.
Network reads go through `gh api` and are cached under <snapdir>.
"""
import json, os, re, subprocess, sys

wt, fmmfile, snap, out = sys.argv[1:5]
REPO = 'dronperminov/FastMatrixMultiplication'
os.makedirs(snap, exist_ok=True)


def gh(path, raw=False):
    key = os.path.join(snap, re.sub(r'[^A-Za-z0-9]+', '_', path)[:180])
    if not os.path.exists(key):
        cmd = ['gh', 'api'] + (['-H', 'Accept: application/vnd.github.raw'] if raw else []) + [path]
        with open(key, 'wb') as f:
            f.write(subprocess.run(cmd, check=True, capture_output=True).stdout)
    return json.load(open(key))


def pins():
    status = subprocess.run(['git', '-C', wt, 'status', '--short', '--untracked-files=all', 'schemes/known'],
                            check=True, capture_output=True, text=True).stdout
    for line in status.splitlines():
        if not line.startswith('??') or 'perminov' not in line:
            continue
        rel = line[3:].strip()
        j = json.load(open(os.path.join(wt, rel)))
        ref = j['lineage_compact']
        yield rel[len('schemes/'):], j, re.search(r'class=(\w+)', ref).group(1), re.search(r'path=([^,]+)', ref).group(1)


fmm = json.load(open(fmmfile))['entries']
today = None
rows = []
for rel, j, cls, path in sorted(pins()):
    shape = 'x'.join(str(x) for x in sorted(j['n']))
    r = j['m']
    classes = ['ZT'] if cls == 'ZT' else ['ZT', 'Z'] if cls == 'Z' else ['ZT', 'Z', 'Q']
    fmm_rows = [e for e in fmm if sorted(e['format']) == sorted(j['n'])]
    if path.startswith('schemes/known/tensor/'):
        e = fmm_rows[0] if fmm_rows else None
        rows.append((rel, 'false', 'FMM-Lille (%s: %s)' % (e['details_url'], e['description']) if e else 'FMM-Lille',
                     'Audit 2027-01-02 (class %s): FMM-Lille\'s tensor dump for the format, re-hosted by Perminov under'
                     ' schemes/known/tensor/; FMM-Lille lists rank %s with the construction above.' % (cls, e['rank'] if e else '?'),
                     cls, shape, r, ''))
        continue
    commits = gh('repos/%s/commits?path=%s&per_page=100' % (REPO, path))
    first = commits[-1]
    date, parent = first['commit']['committer']['date'][:10], first['parents'][0]['sha']
    before = gh('repos/%s/contents/schemes/status.json?ref=%s' % (REPO, parent), raw=True).get(shape, {}).get('ranks', {})
    if today is None:
        today = gh('repos/%s/contents/schemes/status.json' % REPO, raw=True)
    others = sorted({(s['rank'], s['source']) for c in classes for s in today.get(shape, {}).get('schemes', {}).get(c, [])
                     if s['rank'] <= r and s['source'] != path})
    prior = [before[c] for c in classes if c in before and before[c] <= r]
    fmm_low = [e['rank'] for e in fmm_rows if e['rank'] <= r and cls == 'Q']
    note = ('Audit 2027-01-02 (class %s): dated %s (first commit of the path, %s); Perminov\'s status.json at %s'
            ' (its parent): %s; FMM-Lille digest: %s; other sources at most %d today: %s.'
            % (cls, date, first['sha'][:12], parent[:12], '/'.join('%s=%s' % kv for kv in sorted(before.items())),
               ', '.join(str(e['rank']) for e in fmm_rows) or 'none', r, others or 'none'))
    verdict = 'false' if prior or fmm_low or others else 'true'
    rows.append((rel, verdict, '', note, cls, shape, r, date))

with open(out, 'w') as f:
    f.write('file\tdiscovery\tattribution_for_rank\tdiscovery_note\tclass\tformat\trank\tdate\n')
    for row in rows:
        f.write('\t'.join(str(x) for x in row) + '\n')
print(len(rows), 'rows ->', out)
