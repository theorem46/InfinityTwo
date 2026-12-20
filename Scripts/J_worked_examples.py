"""Supplement, Appendix J - the worked examples of The Method, each confirmed by three routes.
Every number the paper states for its six worked examples is held below exactly as stated, and is confirmed in exact
arithmetic by three routes that share no code:
  (1) the reading from the boundary (the core modules);
  (2) an independent route written in this file: the stage-by-stage route where a stage is asserted, exact
      elimination where none is;
  (3) a third route particular to each example: the order of the contents for advection, the closed form evaluated
      from the stated counts for the wave, the law at every interior content for the held ends, the enumeration of
      every path for heat, and the relation among the ratios for viscous Burgers.
Every stated intermediate number and every stated operation count is checked, and one fault per example must fail.
Counts and ratios only; no float. Standard library only. Exits non-zero on any failure."""
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import itertools, sys
from fractions import Fraction as F
import wave_core as W
import elliptic_core as E
import exchange_core as X

MAP = [('J.0', 'workload', 'the six worked examples of The Method are stated and run'),
       ('J.1', 'advection', 'P = (1,3,5,7), V = (3,-1,0,2), C:Q = 1:2, stage 4: three routes return the stated addresses and counts; 2M + 2 operations'),
       ('J.2', 'wave', 'V = (6,0,0,0,0,0), V1 = (0,3,0,0,0,3): the stated chain means and split; three routes return the stated stages 3 and 6; 17M + 4 and 7M + 7 operations'),
       ('J.3', 'Laplace', 'N = 3, A = 2, B = 10: three routes return the stated reading; N + 2 operations'),
       ('J.4', 'Poisson', 'N = 3, A = 0, B = 8, G = (2,0,-2): the stated T, first step and steps; three routes return the stated reading; 4N + 3 operations'),
       ('J.5', 'heat', 'V = (8,0,0,0,0,0), stage 3: the stated path counts; three routes return the stated reading; the total is kept'),
       ('J.6', 'viscous Burgers', 'phi = (1,3,9,3,1,3), stage 1: the stated counts and ratios; three routes return the stated ratios; the stated value from the relation among the ratios'),
       ('J.7', 'faults', 'one fault per example fails to return the stated answer')]

out = []
def chk(name, ok, detail=''): out.append((name, bool(ok), detail))
def tup(xs): return '(' + ', '.join(str(x) for x in xs) + ')'

# ---------------- the examples, exactly as the paper states them ----------------
ADV = dict(P=[1, 3, 5, 7], V=[3, -1, 0, 2], C=1, Q=2, k=4, addresses=[3, 5, 7, 1], counts=[3, -1, 0, 2], ops=10)
WAV = dict(V=[6, 0, 0, 0, 0, 0], V1=[0, 3, 0, 0, 0, 3], R=[2, 0, -1, 0, -1, 0], L=[2, 0, -1, 0, -1, 0], m=1, c0=1,
           stage3=[0, 0, 0, 6, 0, 0], stage6=[6, 0, 0, 0, 0, 0], at3=(2, 2, 1, 1, 6), split_ops=106, read_ops=49)
LAP = dict(N=3, A=2, B=10, step=2, reading=[2, 4, 6, 8, 10], ops=5)
POI = dict(N=3, A=0, B=8, G=[2, 0, -2], T=4, d1=3, steps=[3, 1, 1, 3], reading=[0, 3, 4, 5, 8], source=[2, 0, -2], ops=15)
HEA = dict(V=[8, 0, 0, 0, 0, 0], k=3, paths={1: 3, -1: 3, 3: 1, -3: 1}, reading=[0, 3, 0, 2, 0, 3], total=8)
VIS = dict(phi=[1, 3, 9, 3, 1, 3], k=1, phi1=[3, 5, 3, 5, 3, 1], sigma1=[5, 1, 1, 1, F(1, 5), 1], sigma0=[1, 9, 1, F(1, 9), 1, 1], by_relation=5)

# ---------------- independent routes: no code of the cores ----------------
def adv_stepped(P, V, C, Q, k, sign=1):
    """One displacement C:Q added at each of k stages, round the ring of 2M position units."""
    M = len(P); pos = [F(p) for p in P]
    for _ in range(k): pos = [(x + sign * F(C, Q)) % (2 * M) for x in pos]
    return pos, list(V)

def wave_stepped(V, V1, k):
    """The law across stages from the two asserted stages: u_i(k+1) = u_{i+1}(k) + u_{i-1}(k) - u_i(k-1)."""
    M = len(V); prior, u = [F(x) for x in V], [F(x) for x in V1]
    if k == 0: return prior
    for _ in range(k - 1): prior, u = u, [u[(i + 1) % M] + u[(i - 1) % M] - prior[i] for i in range(M)]
    return u

def held_elimination(N, A, B, G, drop_end=False):
    """Exact elimination on 2u_i - u_{i-1} - u_{i+1} = G_i with the held counts A and B."""
    d = [F(g) for g in G]; d[0] += A
    if not drop_end: d[-1] += B
    diag = [F(2)] * N
    for i in range(1, N):
        w = F(-1) / diag[i - 1]; diag[i] -= w * (-1); d[i] -= w * d[i - 1]
    u = [F(0)] * N; u[-1] = d[-1] / diag[-1]
    for i in range(N - 2, -1, -1): u[i] = (d[i] + u[i + 1]) / diag[i]
    return [F(A)] + u + [F(B)]

def exchange_stepped(V, k, one_way=False):
    """Each count divided equally across its two adjacencies, stage by stage."""
    M = len(V); u = [F(x) for x in V]
    for _ in range(k):
        nxt = [F(0)] * M
        for i in range(M):
            half = u[i] / 2
            nxt[(i + 1) % M] += half; nxt[(i + 1) % M if one_way else (i - 1) % M] += half
        u = nxt
    return u

def by_paths(V, k):
    """Every path of k transfers, enumerated: the count at content i is the sum over paths of V at the path's origin, over 2^k."""
    M = len(V); acc = [F(0)] * M; disp = {}
    for path in itertools.product((1, -1), repeat=k):
        d = sum(path); disp[d] = disp.get(d, 0) + 1
        for i in range(M): acc[i] += V[(i - d) % M]
    return [a / 2 ** k for a in acc], disp

def ratios(u, inverted=False):
    M = len(u)
    return [F(u[(i - 1) % M]) / F(u[(i + 1) % M]) if inverted else F(u[(i + 1) % M]) / F(u[(i - 1) % M]) for i in range(M)]

def by_relation(s):
    """sigma_i(k+1) = sigma_{i-1}(k) (1 + sigma_{i+1}(k)) / (1 + sigma_{i-1}(k)), from the ratios alone."""
    M = len(s)
    return [F(s[(i - 1) % M]) * (1 + s[(i + 1) % M]) / (1 + s[(i - 1) % M]) for i in range(M)]

# ---------------- the six examples ----------------
def advection():
    e = ADV; M = len(e['P'])
    r, ops = W.advect_read(e['P'], e['V'], e['C'], e['Q'], e['k'])
    pos, cnt = adv_stepped(e['P'], e['V'], e['C'], e['Q'], e['k'])
    chk('J.1 advection: the reading returns the stated addresses and counts', [a for a, _ in r] == e['addresses'] and [c for _, c in r] == e['counts'], tup(e['addresses']) + ' carrying ' + tup(e['counts']))
    chk('J.1 advection: the independent stage-by-stage route returns the same', pos == e['addresses'] and cnt == e['counts'])
    # third route: 4 stages at 1:2 are 2 position units, one adjacency: content i stands where content i+1 stood
    chk('J.1 advection: four stages at 1:2 are one adjacency, and each content stands where the next one stood', F(e['C'], e['Q']) * e['k'] == 2 and [e['P'][(i + 1) % M] for i in range(M)] == e['addresses'])
    chk('J.1 advection: the reading costs the stated 10 operations, 2M + 2', ops == e['ops'] == 2 * M + 2)
    return 'advection', [('addresses at stage 4', tup(e['addresses'])), ('counts carried', tup(e['counts']))]

def wave():
    e = WAV; M = len(e['V'])
    sp = W.wave_split(e['V'], e['V1']); R, L, (m0, m1, c0, c1), sops = sp
    chk('J.2 wave: the split returns the stated R and L, and the stated chain means m(k) = 1 and c(k) = (-1)^k', R == e['R'] and L == e['L'] and m0 == m1 == e['m'] and c0 == e['c0'] and c0 + c1 == 0, 'R = L = ' + tup(e['R']))
    r3, rops = W.wave_read(sp, 3); r6, _ = W.wave_read(sp, 6)
    chk('J.2 wave: the reading returns the stated stages 3 and 6', r3 == e['stage3'] and r6 == e['stage6'], tup(e['stage3']) + ' and ' + tup(e['stage6']))
    chk('J.2 wave: the independent stage-by-stage route returns the same', wave_stepped(e['V'], e['V1'], 3) == e['stage3'] and wave_stepped(e['V'], e['V1'], 6) == e['stage6'])
    closed = lambda k: [e['R'][(i - k) % M] + e['L'][(i + k) % M] + e['m'] + (-1) ** i * (-1) ** k * e['c0'] for i in range(M)]
    parts = (e['R'][(3 - 3) % M], e['L'][(3 + 3) % M], e['m'], (-1) ** 3 * (-1) ** 3 * e['c0'])
    chk('J.2 wave: the closed form on the stated counts returns the same, and at content 3, stage 3, it is 2 + 2 + 1 + 1 = 6', closed(3) == e['stage3'] and closed(6) == e['stage6'] and closed(0) == e['V'] and closed(1) == e['V1'] and parts + (sum(parts),) == e['at3'])
    chk('J.2 wave: the split costs the stated 106 operations, 17M + 4, and each stage read 49, 7M + 7', sops == e['split_ops'] == 17 * M + 4 and rops == e['read_ops'] == 7 * M + 7)
    return 'wave', [('R = L', tup(e['R'])), ('stage 3', tup(e['stage3'])), ('stage 6', tup(e['stage6']))]

def laplace():
    e = LAP; N = e['N']
    u, ops = E.held_read(N, e['A'], e['B'])
    chk('J.3 Laplace: the reading returns the stated counts, every step the stated 2', u == e['reading'] and all(u[i + 1] - u[i] == e['step'] for i in range(N + 1)), tup(e['reading']))
    chk('J.3 Laplace: exact elimination returns the same', held_elimination(N, e['A'], e['B'], [0] * N) == e['reading'])
    chk('J.3 Laplace: the stated counts hold the ends and satisfy the law at every interior content', e['reading'][0] == e['A'] and e['reading'][-1] == e['B'] and all(2 * e['reading'][i] == e['reading'][i - 1] + e['reading'][i + 1] for i in range(1, N + 1)))
    chk('J.3 Laplace: the reading costs the stated 5 operations, N + 2', ops == e['ops'] == N + 2)
    return 'Laplace', [('reading', tup(e['reading']))]

def poisson():
    e = POI; N = e['N']; G = e['G']
    u, ops = E.held_read(N, e['A'], e['B'], G)
    T = sum((N + 1 - j) * G[j - 1] for j in range(1, N + 1)); d1 = F(e['B'] - e['A'] + T, N + 1)
    steps = [d1]
    for g in G: steps.append(steps[-1] - g)
    chk('J.4 Poisson: the stated T = 4, first step 3 and steps (3, 1, 1, 3)', T == e['T'] and d1 == e['d1'] and steps == e['steps'], tup(e['steps']))
    chk('J.4 Poisson: the reading returns the stated counts', u == e['reading'] and [u[i + 1] - u[i] for i in range(N + 1)] == e['steps'], tup(e['reading']))
    chk('J.4 Poisson: exact elimination returns the same', held_elimination(N, e['A'], e['B'], G) == e['reading'])
    law = [2 * e['reading'][i] - e['reading'][i - 1] - e['reading'][i + 1] for i in range(1, N + 1)]
    chk('J.4 Poisson: at each interior content twice the count less its two neighbours is the stated source: 2, 0, -2', law == e['source'] == G)
    chk('J.4 Poisson: the reading costs the stated 15 operations, 4N + 3', ops == e['ops'] == 4 * N + 3)
    return 'Poisson', [('steps', tup(e['steps'])), ('reading', tup(e['reading']))]

def heat():
    e = HEA; M = len(e['V'])
    u, _ = X.heat_read(e['V'], e['k'])
    chk('J.5 heat: the reading returns the stated counts', u == e['reading'], tup(e['reading']))
    chk('J.5 heat: the independent stage-by-stage exchange returns the same', exchange_stepped(e['V'], e['k']) == e['reading'])
    p, disp = by_paths(e['V'], e['k'])
    chk('J.5 heat: every path enumerated returns the same; of 8 paths, 3 displace by +1, 3 by -1, 1 by +3 and 1 by -3, and the last two end at one content',
        p == e['reading'] and disp == e['paths'] and sum(disp.values()) == 2 ** e['k'] and (3 % M) == (-3 % M))
    chk('J.5 heat: the total is the stated 8 at stage 0 and at stage 3', sum(e['V']) == sum(e['reading']) == e['total'])
    return 'heat', [('reading at stage 3', tup(e['reading']))]

def viscous():
    e = VIS
    s1, _ = X.viscous_read(e['phi'], e['k']); p1, _ = X.heat_read(e['phi'], e['k']); s0, _ = X.viscous_read(e['phi'], 0)
    chk('J.6 viscous: the reading returns the stated counts at stage 1 and the stated ratios at stages 0 and 1', p1 == e['phi1'] and s1 == e['sigma1'] and s0 == e['sigma0'], tup(e['sigma1']))
    chk('J.6 viscous: the independent stage-by-stage exchange, then the ratio, returns the same', exchange_stepped(e['phi'], e['k']) == e['phi1'] and ratios(e['phi1']) == e['sigma1'] and ratios(e['phi']) == e['sigma0'])
    rel = by_relation(e['sigma0'])
    chk('J.6 viscous: the relation among the stated ratios at stage 0 returns the stated ratios at stage 1, and at content 0 it is 1 x 10 / 2 = 5', rel == e['sigma1'] and rel[0] == e['by_relation']
        and (e['sigma0'][5], 1 + e['sigma0'][1], 1 + e['sigma0'][5]) == (1, 10, 2))
    return 'viscous Burgers', [('counts at stage 1', tup(e['phi1'])), ('ratios at stage 0', tup(e['sigma0'])), ('ratios at stage 1', tup(e['sigma1']))]

EXAMPLES = [advection, wave, laplace, poisson, heat, viscous]

def main():
    stated = []
    for run in EXAMPLES:
        stated.append(run())
    chk('J.0 workload: the six worked examples of The Method are stated and run', len(stated) == 6, ', '.join(n for n, _ in stated))
    # J.7 one fault per example
    a = ADV; chk('J.7 fault caught: advection displaced in the reversed direction', adv_stepped(a['P'], a['V'], a['C'], a['Q'], a['k'], sign=-1)[0] != a['addresses'])
    w = WAV; chk('J.7 fault caught: the wave read with stage 1 taken as stage 0', wave_stepped(w['V'], w['V'], 3) != w['stage3'])
    l = LAP; chk('J.7 fault caught: Laplace with a held end dropped', held_elimination(l['N'], l['A'], l['B'], [0] * l['N'], drop_end=True) != l['reading'])
    p = POI; chk('J.7 fault caught: Poisson with the source entering with the wrong sign', held_elimination(p['N'], p['A'], p['B'], [-g for g in p['G']]) != p['reading'])
    h = HEA; chk('J.7 fault caught: heat with both halves sent one way', exchange_stepped(h['V'], h['k'], one_way=True) != h['reading'])
    v = VIS; chk('J.7 fault caught: viscous Burgers with the ratio inverted', ratios(v['phi1'], inverted=True) != v['sigma1'])

    print('Table J1 - the worked examples of The Method, as stated in the paper and confirmed below')
    for name, rows in stated:
        for what, val in rows: print(f'  {name:16s} {what:22s} {val}')
    print()
    print('Table J2 - protocol mapping')
    for a_, b_, c_ in MAP: print(f'  {a_:6s} | {b_:16s} | {c_}')
    print()
    n = sum(ok for _, ok, _ in out)
    print(f'Table J3 - outputs and verdicts. {"All" if n == len(out) else n} of {len(out)} checks pass.')
    for name, ok, det in out: print(('  [PASS] ' if ok else '  [FAIL] ') + name + (f'  ({det})' if det else ''))
    sys.exit(0 if n == len(out) else 1)

if __name__ == '__main__':
    main()
