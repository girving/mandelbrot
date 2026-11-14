"""Hankel ranks of the model's cascade on island lineages to depth --levels (approach C, self-contained for cluster
CPU jobs).  Level-1 islands: the heaviest own-half single-transit families; level L+1 islands: the children with labels
in L1 (the heaviest one-step labels, both sheets) of the heaviest --rows islands of level L.  Rows: the expanded islands
of each level; columns: one-step labels l = (target, shift relative to the island's j_c) and two-step (l1 ∈ L1, l2);
entries: descendant masses (ichildren, full-precision weights, near field dropped).  Prints mass-weighted ranks per
block, the row space's growth with depth, and timings.

  python3 cascade_hankel2.py single.txt --dir D [--levels 4] [--rows 300,500,500] [--L1 16] [--targets 20] [--threads N]"""
import argparse, os, re, subprocess, time
import numpy as np
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../../build/release/glavaurs')
ap = argparse.ArgumentParser(); ap.add_argument('single'); ap.add_argument('--dir', required=True)
ap.add_argument('--levels', type=int, default=4); ap.add_argument('--rows', default='300,500,500'); ap.add_argument('--L1', type=int, default=16)
ap.add_argument('--targets', type=int, default=20); ap.add_argument('--jlo', type=int, default=-11); ap.add_argument('--jhi', type=int, default=2)
ap.add_argument('--threads', type=int, default=int(os.environ.get('MANDELBROT_THREADS', '2'))); a = ap.parse_args()
rows_per = [int(x) for x in a.rows.split(',')]
os.makedirs(a.dir, exist_ok=True)
env = dict(os.environ, GL_SIDE='-1', ICH_DEBUG='1', GL_GPU='0')
t0 = time.time()
comps = []
for l in open(a.single):
    f = l.split(); sat = f[0].startswith('sat'); n = int(f[0][3:]) if sat else int(f[0])
    comps.append(('B%d' % len(comps) if sat else 'F%d' % len(comps), n, complex(float(f[1]), float(f[2])), float(f[3]), float(f[5]), sat))
info = {c[0]: c for c in comps}
cut = (-0.16135210336424927 - 4.1583377953217475) / 2
own = [c for c in comps if c[2].imag > cut]
targets = [c for c in own if c[5]] + sorted([c for c in own if not c[5]], key=lambda c: -c[3])[:a.targets]
tset = {t[0] for t in targets}
def isl_of(err):
    isl = {}
    for l in err.splitlines():
        m = re.match(r"(\S+)~\S+: σ_c (\S+?)([+-][0-9.e+-]+)i .* κ'' (\S+)", l)
        if m: isl[m.group(1)] = (complex(float(m.group(2)), float(m.group(3))), float(m.group(4)))
    return isl
def run(name, sources):   # sources: (name, r, σ, n); cached; returns children per source
    o = os.path.join(a.dir, name)
    if not os.path.exists(o):
        lines = []
        for nm, r, s, n in sources:
            jc = -(n + 1)
            for tn, ntt, ct, _, _, _ in targets:
                lines.append('%s~%s %d %.17g %.17g %d %.17g %.17g %d %d' % (nm, tn, r, s.real, s.imag, ntt, ct.real, ct.imag, jc + a.jlo, jc + a.jhi))
        t = time.time()
        res = subprocess.run([B, '1', '2', 'ichildren', str(a.threads)], input='\n'.join(lines) + '\n', capture_output=True, text=True, env=env)
        open(o, 'w').write(res.stdout); open(o + '.err', 'w').write(res.stderr)
        print('  %s: %d islands, %d paths, %.0f s' % (name, len(sources), len(lines) * 2 * (a.jhi - a.jlo + 1), time.time() - t), flush=True)
    out, err = open(o).read(), open(o + '.err').read()
    isl = isl_of(err); nof = {nm: n for nm, r, s, n in sources}; kids = {}
    for l in out.splitlines():
        f = l.split(); nm, br, j = f[0].rsplit('|', 2); src, t = nm.rsplit('~', 1); w = float(f[3])
        if w >= 1 or src not in isl or t not in tset: continue
        c = complex(float(f[1]), float(f[2])); sc, k2 = isl[src]
        if c.imag <= cut or 0.5 * k2 * abs(c - sc) ** 2 < 0.03: continue
        kids.setdefault(src, []).append(((t, int(j) + nof[src] + 1), br, c, info[t][4] * w, info[t][1] - int(j)))
    return kids
# level 1
src = [(c[0], 2, c[2], c[1]) for c in sorted([c for c in own if not c[5]], key=lambda c: -c[3])[:rows_per[0]]]
mass = {c[0]: c[3] for c in own}
kids = run('lev1.txt', src)
expanded = {1: [s[0] for s in src if s[0] in kids]}
tot = {}
for s in expanded[1]:
    for lab, br, c, m, n in kids[s]: tot[lab] = tot.get(lab, 0) + m
L1 = sorted(tot, key=lambda l: -tot[l])[:a.L1]
print('L1 labels:', L1, flush=True)
for L in range(2, a.levels + 1):
    par = expanded[L - 1] if L == 2 else sorted([s for s in expanded[L - 1] if s in kids], key=lambda s: -mass[s])[:rows_per[min(L - 2, len(rows_per) - 1)]]
    expanded[L - 1] = par
    src = []
    for p in par:
        for lab, br, c, m, n in kids.get(p, []):
            if lab in L1:
                nm = '%s/%s#%d#%s' % (p, lab[0], lab[1], br); src.append((nm, L + 1, c, n)); mass[nm] = m
    k = run('lev%d.txt' % L, src)
    kids.update(k)
    expanded[L] = [s[0] for s in src if s[0] in k]
print('islands with children by level:', {L: len(v) for L, v in expanded.items()}, '(%.0f s)' % (time.time() - t0), flush=True)
def child(X, lab, br): return '%s/%s#%d#%s' % (X, lab[0], lab[1], br)
cols1 = sorted({lab for v in expanded.values() for X in v for lab, *_ in kids.get(X, [])})
c1i = {c: i for i, c in enumerate(cols1)}
cols2 = sorted({(l1, lab) for L in expanded for X in expanded[L] for l1 in L1 for br in '+-' for lab, *_ in kids.get(child(X, l1, br), [])})
c2i = {c: i for i, c in enumerate(cols2)}
def block(L, two):
    rows = [X for X in expanded[L] if X in kids]
    if two: rows = [X for X in rows if any(child(X, l1, br) in kids for l1 in L1 for br in '+-')]
    H = np.zeros((len(rows), len(cols2) if two else len(cols1)))
    for i, X in enumerate(rows):
        for lab, br, c, m, n in kids[X]:
            if not two: H[i, c1i[lab]] += m
            elif lab in L1:
                for lab2, br2, c2, m2, n2 in kids.get(child(X, lab, br), []): H[i, c2i[(lab, lab2)]] += m2
    return H
def ranks(M, lab):
    if M.size == 0 or M.sum() == 0: print('  %-46s (empty)' % lab); return
    s = np.linalg.svd(M / M.sum(), compute_uv=False); s = s / s[0]
    print('  %-46s %4d rows: rank at 1e-2/4/6/8/10/12: %s' % (lab, M.shape[0], ' '.join('%3d' % int((s > e).sum()) for e in (1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12))), flush=True)
print('mass-weighted ranks (each block normalized to unit mass):')
B1 = {L: block(L, False) for L in expanded}
B2 = {L: block(L, True) for L in expanded if L < a.levels}
for L in sorted(B1): ranks(B1[L], 'level-%d rows, one-step suffixes' % L)
for L in sorted(B2): ranks(B2[L], 'level-%d rows, two-step suffixes' % L)
print('row space growth with depth (one-step suffixes):')
for L in sorted(B1):
    ranks(np.vstack([B1[k] / B1[k].sum() for k in sorted(B1) if k <= L and B1[k].sum() > 0]), 'levels 1..%d' % L)
print('row space growth with depth (two-step suffixes):')
for L in sorted(B2):
    ranks(np.vstack([B2[k] / B2[k].sum() for k in sorted(B2) if k <= L and B2[k].sum() > 0]), 'levels 1..%d' % L)
print('done, %.0f s' % (time.time() - t0))
