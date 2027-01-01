"""Discovery audit of the pins written on 2027-01-01 by the upstream-freshness pass
(ImportUpstreamSchemeRepos --pin-large: Cloudroom schemes/ties/, Sidebottom oblique/, Paprzycki's nested
indexes and unindexed files).

usage: python3 -I freshness_pins_audit.py <schemes_worktree> <newfiles.txt> <snapdir> <fmm-lille-catalog.json> <out.tsv>

Date of a pin: the author's declared `upstream_contribution.published` when the index gives one, else the
date its pinned path first appears in the origin's history (GitHub commits API, oldest commit touching the
path). Verdict per file (CLAUDE.md "Distinguish discoveries from re-discoveries"), in the file's class
(ZT/Z compare with Z-valid ranks, Q with Q-valid ranks):
  - false when the rank is at least the naive count (n·m·p, or m·p for a vector shape): nothing was found;
  - false when the same source publishes a lower rank at that format and class (the file is a spare);
  - false when Perminov's schemes/status.json at the last commit before that date already lists a rank at most
    the file's (attribution_for_rank = that entry's source);
  - false when another file of our catalog at most as low, not derived from this source, is dated (declared
    contribution or upstream_seen) strictly before it (attribution = its source);
  - true when nothing known today, in our catalog (other sources) or FMM-Lille's digest (Q only), is at most
    as low;
  - TBD otherwise: a lower-or-equal rank exists today whose date we cannot order against this one.
Network reads go through `gh api` and are cached under <snapdir>.
"""
import collections, json, os, re, subprocess, sys

wt, newlist, snap, fmmfile, out = sys.argv[1:6]
REGISTRY = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'references', 'catalogs',
                        'upstream-repositories.json')
PERMINOV = 'dronperminov/FastMatrixMultiplication'
os.makedirs(snap, exist_ok=True)


def gh_json(path, cache):
    f = os.path.join(snap, re.sub(r'[^A-Za-z0-9._-]', '_', cache))
    if not os.path.exists(f):
        data = subprocess.run(['gh', 'api', path], check=True, capture_output=True).stdout
        open(f, 'wb').write(data)
    return json.load(open(f, 'rb'))


def first_commit_date(repo, path):
    commits = gh_json(f'repos/{repo}/commits?path={path}&per_page=100', f'c-{repo}-{path}.json')
    return commits[-1]['commit']['committer']['date'][:10] if commits else None


STATUS = {}


def status_before(date):
    if date in STATUS:
        return STATUS[date]
    c = gh_json(f'repos/{PERMINOV}/commits?path=schemes/status.json&until={date}T00:00:00Z&per_page=1',
                f'status-commit-{date}.json')[0]
    sha = c['sha']
    f = os.path.join(snap, 'status-' + sha + '.json')
    if not os.path.exists(f):
        subprocess.run(['curl', '-fsS', '-o', f,
                        f'https://raw.githubusercontent.com/{PERMINOV}/{sha}/schemes/status.json'], check=True)
    STATUS[date] = (sha, json.load(open(f)))
    return STATUS[date]


def perminov_source(path):
    """The source label of a status.json `source` path (schemes/known/<sub>/… or Perminov's own results)."""
    reg = json.load(open(REGISTRY))
    m = re.match(r'schemes/known/([^/]+)/', path or '')
    if not m:
        return 'Perminov FastMatrixMultiplication (' + (path or 'status.json') + ')'
    sub = m.group(1)
    for e in reg['nonRepoPerminovSubtrees']:
        if e['subtree'] == sub and e.get('source'):
            return e['source'] + ' (via Perminov ' + path + ')'
    for e in reg['repositories']:
        if e.get('perminovMirror') == sub or ('schemes/known/' + sub + '/') in e['pathPattern']:
            return e['source'] + ' (via Perminov ' + path + ')'
    return 'Perminov known/' + sub + ' (' + path + ')'


def key(n):
    return 'x'.join(str(x) for x in sorted(n))


def date_of(d):
    c = d.get('upstream_contribution') or {}
    if isinstance(c, dict) and c.get('published'):
        return c['published'][:10]
    s = d.get('upstream_seen') or {}
    return s.get('no_later_than') if isinstance(s, dict) else None


def valid_in(d, cls):
    f = set(d.get('fields') or [])
    return ('Z' in f) if cls in ('ZT', 'Z') else ('Q' in f)


# Our catalog today, by shape.
cat = collections.defaultdict(list)
for dp, _, fs in os.walk(os.path.join(wt, 'schemes')):
    for fn in fs:
        if not fn.endswith('.json'):
            continue
        p = os.path.join(dp, fn)
        try:
            d = json.load(open(p))
        except Exception:
            continue
        if not isinstance(d.get('n'), list) or d.get('m') is None:
            continue
        cat[key(d['n'])].append((os.path.relpath(p, wt), d))

fmm = {}
for e in json.load(open(fmmfile))['entries']:
    fmm[key(e['format'])] = min(fmm.get(key(e['format']), 10 ** 9), e['rank'])

mine = collections.defaultdict(lambda: 10 ** 9)
for rel in open(newlist):
    rel = rel.strip()
    if rel:
        d = json.load(open(os.path.join(wt, rel)))
        c = re.search(r'class=([A-Z0-9]+)', d['lineage_str']).group(1)
        k = (d['source'], key(d['n']), 'Z' if c in ('ZT', 'Z') else 'Q')
        mine[k] = min(mine[k], d['m'])

rows = []
for rel in open(newlist):
    rel = rel.strip()
    if not rel:
        continue
    d = json.load(open(os.path.join(wt, rel)))
    lin = d['lineage_str']
    repo = re.search(r'repo=([^,]+)', lin).group(1)
    cls = re.search(r'class=([A-Z0-9]+)', lin).group(1)
    path = d['original_source_path']
    r = d['m']
    k = key(d['n'])
    date = ((d.get('upstream_contribution') or {}).get('published') or first_commit_date(repo, path) or '')[:10]
    ssha, status = status_before(date)
    e = status.get(k, {})
    ranks = e.get('ranks', {})
    tags = ('ZT', 'Z') if cls in ('ZT', 'Z') else ('ZT', 'Z', 'Q')
    listed = [s for t in tags for s in e.get('schemes', {}).get(t, []) if s['rank'] <= r]
    listed.sort(key=lambda s: s['rank'])
    others = [(p, o) for p, o in cat[k] if o.get('m', 10 ** 9) <= r and valid_in(o, cls)
              and repo not in json.dumps(o.get('lineage', ''))]
    others.sort(key=lambda x: x[1]['m'])
    dated_before = [(p, o) for p, o in others if date_of(o) and date_of(o) < date]
    fmm_now = fmm.get(k, 10 ** 9) if cls == 'Q' else 10 ** 9
    ctx = (f"Audit 2027-01-01 ({repo}, class {cls}): dated {date} "
           + ("(declared contribution)" if (d.get('upstream_contribution') or {}).get('published') else "(first commit of the path)")
           + f"; Perminov's status.json at {ssha[:12]} (last before it): ZT/Z/Q = "
           + f"{ranks.get('ZT', '-')}/{ranks.get('Z', '-')}/{ranks.get('Q', '-')}.")
    dims = sorted(d['n'])
    naive = dims[0] * dims[1] * dims[2]
    lower_own = mine[(d['source'], k, 'Z' if cls in ('ZT', 'Z') else 'Q')]
    if r >= naive:
        v, att, note = 'false', 'naive algorithm', ctx + f" Rank {r} is the naive count {naive}."
    elif lower_own < r:
        v, att, note = 'false', d['source'], ctx + f" The same source publishes {lower_own} at this format and class."
    elif listed:
        v, att = 'false', perminov_source(listed[0].get('source'))
        note = ctx + f" A {listed[0]['rank']} was already listed then."
    elif dated_before:
        p, o = dated_before[0]
        v, att = 'false', o.get('source', p)
        note = ctx + f" {o.get('source')} r{o['m']} ({os.path.basename(p)}) is dated {date_of(o)}, earlier."
    elif not others and fmm_now > r:
        v, att, note = 'true', '', ctx + " Nothing at most as low is known in our catalog (other sources) or FMM-Lille today."
    else:
        low = min([o['m'] for _, o in others] + [fmm_now])
        v, att = 'TBD', ''
        note = ctx + f" A {low} exists today (ours or FMM-Lille) whose date cannot be ordered against this file."
    rows.append((rel[len('schemes/'):] if rel.startswith('schemes/') else rel, v, att, note, repo, cls, k, r, date))

with open(out, 'w') as o:
    o.write('file\tdiscovery\tattribution_for_rank\tdiscovery_note\trepo\tclass\tformat\trank\tdate\n')
    for x in rows:
        o.write('\t'.join(str(c) for c in x) + '\n')
print(collections.Counter((x[4], x[1]) for x in rows))
