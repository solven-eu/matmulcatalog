"""Discovery audit of newly pinned Orly files. usage: audit.py <schemes_worktree> <newfiles.txt> <snapdir> <dates.txt> <out.tsv>"""
import json, sys, os, re
wt, newlist, snap, datesf, out = sys.argv[1:6]
def srt(f): return tuple(sorted(f))
dates = {}
for l in open(datesf):
    p = l.split()
    if len(p) == 3: dates[(p[0], p[1])] = p[2]
# --- priors
fmm = {srt(e['format']): e for e in json.load(open(snap + '/fmm-1201.json'))['entries']}
perm = {}
for e in json.load(open(snap + '/perm-1130.json'))['entries']:
    perm.setdefault(srt(e['format']), []).append(e)
repos = json.load(open(snap + '/repos-1212.json'))['repos']
repo_rank = {}
for key, r in (repos.items() if isinstance(repos, dict) else repos):
    if r['source'] == 'Orly 2026': continue
    for fmt, v in r['ranks'].items():
        s = srt(int(x) for x in fmt.split('x'))
        repo_rank.setdefault(s, []).append((v['rank'], r['source'], r['repo'] + '/' + v['path']))
cats = {'2026-12-11T16:13:25Z': json.load(open(snap + '/catalog-04bbdcfb75.json'))['schemes'],
        '2026-12-02T04:10:54Z': json.load(open(snap + '/catalog-703a136b2a.json'))['schemes']}
def is_orly(e):
    s = (e.get('source') or '') + ' ' + (e.get('lineage_compact') or '') + ' ' + (e.get('file') or '')
    return 'Orly' in s or 'aviv' in s.lower() or 'orly' in s.lower()
catidx = {}
for k, sch in cats.items():
    idx = {}
    for e in sch:
        if e.get('commutative'): continue
        idx.setdefault(srt(e['format']), []).append(e)
    catidx[k] = idx
def cat_for(d):
    ks = sorted(k for k in cats if k < d)
    return ks[-1] if ks else None
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import closure as CL
def bases(ck, over):
    b = {}
    def put(sh, r, lab):
        if r < b.get(sh, (10**9,))[0]: b[sh] = (r, lab)
    if over == 'Q':
        for sh, e in fmm.items():
            if not any('orly' in r.lower() for r in e['references']): put(sh, e['rank'], 'FMM')
    for sh, es in perm.items():
        for e in es:
            if over == 'Q' or e['field'] in ('Z', 'ZT'): put(sh, e['rank'], 'Perminov')
    if over == 'Q':
        for sh, xs in repo_rank.items():
            for rk, src, p in xs: put(sh, rk, src)
    for sh, es in catidx[ck].items():
        for e in es:
            if is_orly(e) or over not in (e.get('fields') or []): continue
            put(sh, e['rank'], 'catalog')
    return b
closures = {(ck, over): CL.closure(bases(ck, over)) for ck in cats for over in ('Q', 'Z')}
gists = json.load(open(snap + '/orly-gists.json'))
# --- new files
pre = []
for rel in open(newlist):
    rel = rel.strip()
    if not rel: continue
    d0 = json.load(open(os.path.join(wt, rel)))
    if d0.get('source') != 'Orly 2026': continue
    rp = re.search(r'repo=([^,]+)', d0.get('lineage_str', '')).group(1)
    pre.append((srt(d0['n']), d0['m'], dates.get((rp, d0.get('original_source_path'))), rp + '/' + d0.get('original_source_path')))
rows = []
for rel in open(newlist):
    rel = rel.strip()
    if not rel: continue
    d = json.load(open(os.path.join(wt, rel)))
    if d.get('source') != 'Orly 2026': continue
    lin = d.get('lineage_str', '')
    repo = re.search(r'repo=([^,]+)', lin).group(1)
    path = d.get('original_source_path')
    D = dates.get((repo, path))
    s = srt(d['n']); R = d['m']; fields = d.get('fields', [])
    cls = 'ZT' if d.get('zt') else ('Z' if 'Z' in fields else 'Q')
    integer = cls in ('Z', 'ZT')
    ev = []  # (rank, label, over) priors at date D
    f = fmm.get(s)
    if f and not any('orly' in r.lower() for r in f['references']):
        ev.append((f['rank'], 'FMM-Lille index (digest of 2026-12-01): ' + (', '.join(f['references']) or f['description']), 'Q'))
    for e in perm.get(s, []):
        ev.append((e['rank'], "Perminov's catalog (status of 2026-11-30, " + e['field'] + ')', 'Z' if e['field'] in ('Z', 'ZT') else 'Q'))
    for rk, src, p in repo_rank.get(s, []):
        ev.append((rk, src + ' (' + p + ', listed 2026-12-12)', 'Q'))
    ck = cat_for(D) if D else None
    orly_prior = []
    if ck:
        for e in catidx[ck].get(s, []):
            over = 'Z' if 'Z' in (e.get('fields') or []) else ('Q' if 'Q' in (e.get('fields') or []) else None)
            if over is None: continue
            if is_orly(e):
                orly_prior.append((e['rank'], e.get('file'), over))
            else:
                ev.append((e['rank'], 'this catalog at ' + ck[:10] + ': ' + (e.get('source') or '?') + ' (' + e.get('file', '') + ')', over))
    for posted, issue in gists.get('%dx%dx%d' % s, []):
        orly_prior.append((posted, 'issue #%s of solven-eu/matmulcatalog (2026-12-09)' % issue, 'Q'))
        # our stubs reproducing a gist's rank came after it: the rank is Orly's
        ev[:] = [x for x in ev if not (x[1].startswith('this catalog') and x[0] >= posted)]
    for s2, r2, d2, p2 in pre:
        if s2 == s and d2 and D and d2 < D and r2 <= R:
            orly_prior.append((r2, p2 + ' (committed ' + d2[:10] + ')', 'Q'))
    for over in ('Q', 'Z'):
        if over == 'Z' and not integer: continue
        cl = closures[(ck, over)] if ck else None
        if cl:
            v, w = cl[s]
            if w != 'naive' and ('⊗' in w or '+' in w):
                ev.append((v, 'a composition of what was known then (' + w + ', parts from FMM-Lille 2026-12-01 / Perminov 2026-11-30 / this catalog at ' + ck[:10] + ')', over))
    def best(over_set):
        c = [x for x in ev if x[2] in over_set]
        return min(c, key=lambda x: x[0]) if c else None
    bq = best({'Q', 'Z'}); bz = best({'Z'})
    oq = min([x for x in orly_prior], key=lambda x: x[0], default=None)
    oz = min([x for x in orly_prior if x[2] == 'Z'], key=lambda x: x[0], default=None)
    note_prior = 'prior best over Q: ' + (('%d (%s)' % (bq[0], bq[1])) if bq else 'none listed') + (
        '; over Z: ' + (('%d (%s)' % (bz[0], bz[1])) if bz else 'none listed') if integer else '')
    fmm_now = None
    if not D:
        verdict, attr, why = 'TBD', '', 'publication date unknown'
    elif bq and bq[0] <= R and (not integer or (bz and bz[0] <= R)):
        b = bz if integer else bq
        verdict, attr = 'false', 'Rank %d%s reached before Aviv Orly\'s file (%s) by %s' % (b[0], ' over Z' if integer else '', D[:10], b[1])
        why = 'not first'
    elif (oq and oq[0] <= R and not integer) or (integer and oz and oz[0] <= R):
        o = oz if integer else oq
        verdict, attr = 'false', 'Rank %d first published by Aviv Orly in an earlier release (%s, held here as %s)' % (o[0], 'before ' + D[:10], o[1])
        why = 'earlier Orly'
    else:
        verdict, attr = 'true', ''
        over = 'Z' if integer and (bq and bq[0] <= R) else ('ZT/Z' if integer else 'Q')
        why = 'first over ' + ('Z (a lower or equal rank was known over Q only)' if integer and bq and bq[0] <= R else ('Q (and Z)' if integer else 'Q'))
    note = ('Aviv Orly, %s (%s, file %s committed %s), CC BY 4.0. Non-commutative, class %s. Discovery audit 2026-12-31 '
            'against the state at that date: %s; Orly\'s own earlier files excluded. Verdict: %s. An upper bound, not an optimum.') % (
        'github.com/' + repo, 'pinned', path, D or '?', cls, note_prior,
        {'true': 'a first (' + why + ')', 'false': 'not a first', 'TBD': 'undetermined (' + why + ')'}[verdict])
    rows.append((rel.split('schemes/', 1)[1] if rel.startswith('schemes/') else rel, verdict, attr, note, '%dx%dx%d' % s, R, cls, D or '', bq[0] if bq else '', bz[0] if bz else ''))
with open(out, 'w') as f:
    f.write('# Discovery audit of the Aviv Orly files pinned 2026-12-31 (exact import gate). Generated from the reference\n'
            '# snapshots in force at each file\'s commit date: FMM-Lille digest 2026-12-01, Perminov 2026-11-30, upstream-repo-ranks\n'
            '# 2026-12-12, this catalog\'s manifest at the last regeneration before the date (Orly-derived entries excluded).\n')
    f.write('file\tdiscovery\tattribution_for_rank\tdiscovery_note\tshape\trank\tclass\tpublished\tprior_best_Q\tprior_best_Z\n')
    for r in sorted(rows, key=lambda r: r[0]):
        f.write('\t'.join(str(x) for x in r) + '\n')
from collections import Counter
print(Counter(r[1] for r in rows))
