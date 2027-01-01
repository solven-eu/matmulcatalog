import itertools
MAXD = 32
def closure(base):
    """base: {sorted shape: (rank, label)} -> {shape: (rank, witness)} under concat (any axis) + Kronecker."""
    R = {}
    shapes = sorted({(a, b, c) for a in range(1, MAXD+1) for b in range(a, MAXD+1) for c in range(b, MAXD+1)}, key=lambda s: s[0]*s[1]*s[2])
    for s in shapes:
        a, b, c = s
        best = base.get(s, (a*b*c, 'naive'))
        if a*b*c < best[0]: best = (a*b*c, 'naive')
        if a == 1 and b*c < best[0]: best = (b*c, 'naive')
        dims = list(s)
        for i in range(3):
            for x in range(1, dims[i]//2+1):
                d1 = dims.copy(); d1[i] = x; d2 = dims.copy(); d2[i] = dims[i]-x
                s1, s2 = tuple(sorted(d1)), tuple(sorted(d2))
                v = R[s1][0] + R[s2][0]
                if v < best[0]: best = (v, '⟨%s:%d⟩ + ⟨%s:%d⟩' % ('×'.join(map(str, s1)), R[s1][0], '×'.join(map(str, s2)), R[s2][0]))
        for perm in set(itertools.permutations(s)):
            A, B, C = perm
            for a1 in [d for d in range(1, A+1) if A % d == 0]:
                for b1 in [d for d in range(1, B+1) if B % d == 0]:
                    for c1 in [d for d in range(1, C+1) if C % d == 0]:
                        f1 = tuple(sorted((a1, b1, c1))); f2 = tuple(sorted((A//a1, B//b1, C//c1)))
                        if f1 == (1,1,1) or f2 == (1,1,1): continue
                        v = R[f1][0] * R[f2][0]
                        if v < best[0]: best = (v, '⟨%s:%d⟩ ⊗ ⟨%s:%d⟩' % ('×'.join(map(str, f1)), R[f1][0], '×'.join(map(str, f2)), R[f2][0]))
        R[s] = best
    return R
