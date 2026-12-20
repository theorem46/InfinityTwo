"""Supplement, Appendix B - linear advection from the boundary.
The boundary asserts M contents on a ring at position counts P_i = 2i+1, each carrying a signed count V_i at
resolution Q, and one common displacement C:Q per stage. The answer at any stage is read in one pass (wave_core).
Ground truth is the finite answer; the continuum and the grid schemes are measured against it. Standard library only."""
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import math, random, sys
from fractions import Fraction as F
import wave_core as W
import classical as Cl

MAP = [('B.1', 'the reading', 'each content at P_i + k C/Q (mod 2M) carrying V_i equals the independent stage-by-stage route'),
       ('B.2', 'no meeting', 'every adjacent separation stays 2 at every stage; the cyclic order is kept'),
       ('B.3', 'the continuum', 'the continuum departs from the finite answer by at most half a count, at every stage'),
       ('B.4', 'grid schemes', 'upwind and Lax-Wendroff at Courant 0.5 depart from the finite answer; the departure grows with t'),
       ('B.5', 'upwind at Courant 1', 'stepped in exact arithmetic it returns the reading exactly: the reading, stepped'),
       ('B.6', 'cost', 'the reading costs 2M + 2 operations at every stage, less than every scheme at every row'),
       ('B.7', 'faults', 'each injected fault fails its check'),
       ('B.8', 'substrate speed', 'every displacement asserted in this appendix stands within sqrt(2s) adjacencies per stage (corr. P1 Thm 47.2), decided exactly with the brackets of P1 Thm 25.3')]

out = []; DISPS = []                 # every asserted displacement, in adjacencies (2 position units) per stage
def chk(name, ok, detail=''): out.append((name, bool(ok), detail))

def stepped(P, V, C, Q, k_num, k_den):
    """Independent route: the displacement added one sub-stage of 1/k_den at a time, k_num times."""
    M = len(P); pos = [F(p) for p in P]; step = F(C, Q) / k_den
    for _ in range(k_num): pos = [(x + step) % (2 * M) for x in pos]
    return list(zip(pos, V))

def main():
    rng = random.Random(20261219)
    f1 = f2 = 0; n_rows = 0
    for _ in range(150):
        M = rng.randint(2, 40); Q = rng.choice([1, 2, 3, 7, 10, 1000]); C = rng.randint(-2 * Q, 2 * Q); DISPS.append(F(abs(C), 2 * Q))
        P = [2 * i + 1 for i in range(M)]; V = [rng.randint(-99, 99) for _ in range(M)]
        for _ in range(6):
            kn, kd = rng.randint(0, 60), rng.randint(1, 5); k = F(kn, kd)
            r, _ops = W.advect_read(P, V, C, Q, k)
            f1 += (r != stepped(P, V, C, Q, kn, kd))
            pos = [a for a, _ in r]
            seps = [(pos[(i + 1) % M] - pos[i]) % (2 * M) for i in range(M)]
            f2 += any(s != 2 for s in seps) if M > 1 else 0
            n_rows += 1
    chk('B.1 the one-pass reading equals the independent stage-by-stage route', f1 == 0 and n_rows > 0, f'{n_rows} rows, stages p/q')
    chk('B.2 every adjacent separation stays 2 at every stage; no two contents meet', f2 == 0)

    Q = 10 ** 12; C = Q; DISPS.append(F(C, 2 * Q))
    print("Table B1 - the continuum and the grid schemes against the finite answer (ring, c = 1, Q = 1e12, read at even stages)")
    print(f"  {'M':>5} {'t':>8}  {'method':30s} {'departure from the finite answer':>32} {'RAM ops':>12}")
    rows = {}; cont_ok = cost_ok = True
    for M, targets in ((256, (3.0, 30.0, 300.0)), (1024, (3.0, 30.0))):
        a = 2 * math.pi / M; x = [(2 * i + 1) * a / 2 for i in range(M)]; P = [2 * i + 1 for i in range(M)]
        V = [int(round(Q * Cl.u0(s))) for s in x]
        for tt in targets:
            k = 2 * int(round(tt / a)); t = k * a / 2; sh = k // 2
            r, rl_ops = W.advect_read(P, V, C, Q, k)
            fin = [None] * M
            for addr, cnt in r: fin[int((addr - 1) / 2) % M] = cnt / Q       # the content standing at each position
            chk(f'B.6 M={M} t={t:.3f}: the reading costs 2M + 2 operations', rl_ops == 2 * M + 2)
            dc = max(abs(Cl.u0(x[(i - sh) % M]) - fin[i]) for i in range(M))   # the continuum at its exact feet
            cont_ok = cont_ok and dc <= 0.5 / Q * 1.0001
            res = [('Continuum (characteristics)', dc, None)]
            for name, fn in (('Upwind, Courant 0.5', Cl.upwind), ('Lax-Wendroff, Courant 0.5', Cl.lax_wendroff)):
                o = Cl.Ops(); u = fn([Cl.u0(s) for s in x], 0.5, k, o)
                res.append((name, max(abs(u[i] - fin[i]) for i in range(M)), o.n))
            res.append(('Reading from the boundary', 0.0, rl_ops))
            for name, d, ops in res:
                print(f"  {M:5d} {t:8.3f}  {name:30s} {('exact' if name.startswith('Reading') else f'{d:.2e}'):>32} {('' if ops is None else f'{ops:,d}'):>12}")
                rows[(M, round(t), name)] = d
                if ops is not None and not name.startswith('Reading'): cost_ok = cost_ok and rl_ops < ops
            sys.stdout.flush()
    chk('B.3 the continuum departs from the finite answer by at most half a count at every row', cont_ok, 'half a count = 5e-13')
    gu = rows[(256, 300, 'Upwind, Courant 0.5')] / rows[(256, 3, 'Upwind, Courant 0.5')]
    gl = rows[(256, 300, 'Lax-Wendroff, Courant 0.5')] / rows[(256, 3, 'Lax-Wendroff, Courant 0.5')]
    chk('B.4 gate: at M = 1024, t = 3 each scheme stands within its order of the finite answer before any cost is compared',
        rows[(1024, 3, 'Upwind, Courant 0.5')] < 0.05 and rows[(1024, 3, 'Lax-Wendroff, Courant 0.5')] < 1e-3,
        f"upwind {rows[(1024, 3, 'Upwind, Courant 0.5')]:.1e}, Lax-Wendroff {rows[(1024, 3, 'Lax-Wendroff, Courant 0.5')]:.1e}")
    chk('B.4 upwind and Lax-Wendroff at Courant 0.5 depart, and the departure grows from t = 3 to t = 300', gu > 2 and gl > 10, f'growth {gu:.0f}x and {gl:.0f}x')
    chk('B.6 the reading costs less than every scheme at every row', cost_ok)

    # A.5: upwind at Courant 1 in exact arithmetic is the reading, stepped
    mism = 0; DISPS.append(F(2, 2))
    for M in (5, 16, 33):
        V = [F(rng.randint(-50, 50)) for _ in range(M)]; P = [2 * i + 1 for i in range(M)]; u = list(V)
        for k in range(1, 3 * M):
            u = [u[i] - 1 * (u[i] - u[i - 1]) for i in range(M)]          # upwind, Courant 1, one grid point per step
            r, _ = W.advect_read(P, V, 2, 1, k)                            # displacement one adjacency (2 position units) per stage
            at = [None] * M
            for addr, cnt in r: at[int((addr - 1) / 2) % M] = cnt
            mism += (at != u)
    chk('B.5 upwind at Courant 1, stepped in exact arithmetic, returns the reading exactly at every stage', mism == 0)

    # A.7 faults
    def read_late(P, V, C, Q, k): return W.advect_read(P, V, C, Q, k + 1)
    def read_flip(P, V, C, Q, k): return W.advect_read(P, V, -C, Q, k)
    def read_shift(P, V, C, Q, k):
        r, o = W.advect_read(P, V, C, Q, k); return [(r[i][0], r[(i + 1) % len(r)][1]) for i in range(len(r))], o
    def read_q(P, V, C, Q, k): return W.advect_read(P, V, C, Q + 1, k)
    rf = random.Random(11)
    for desc, fn in (('the reading taken one stage late', read_late), ('the displacement read in the reversed direction of transfer', read_flip),
                     ('each count read from the neighbouring content', read_shift), ('the resolution misread as Q + 1', read_q)):
        caught = False
        for _ in range(20):
            M = rf.randint(3, 12); Qf = rf.choice([2, 3, 5]); Cf = rf.randint(1, 2 * Qf); DISPS.append(F(Cf, 2 * Qf)); P = [2 * i + 1 for i in range(M)]
            V = [rf.randint(-9, 9) for _ in range(M)]; kn, kd = rf.randint(1, 20), rf.randint(1, 3)
            if fn(P, V, Cf, Qf, F(kn, kd))[0] != stepped(P, V, Cf, Qf, kn, kd): caught = True; break
        chk(f'B.7 fault caught: {desc}', caught)

    lo, hi = W.brackets()
    chk('B.8 the Fibonacci brackets enclose s exactly: s_lo^2 + s_lo < 1 < s_hi^2 + s_hi', lo * lo + lo < 1 < hi * hi + hi)
    chk('B.8 the decision is exact on both sides: 1 is not beyond sqrt(2s), and 9/8 is not within it',
        not W.exceeds_substrate(1, hi) and not W.within_substrate(F(9, 8), lo) and W.exceeds_substrate(F(9, 8), hi))
    chk('B.8 every displacement asserted in this appendix stands within the substrate speed sqrt(2s)', len(DISPS) > 0 and all(W.within_substrate(d, lo) for d in DISPS),
        f'{len(DISPS)} assertions, largest {max(DISPS)} adjacency per stage')
    chk('B.8 fault caught: a displacement of 3/2 adjacencies per stage exceeds sqrt(2s)', W.exceeds_substrate(F(3, 2), hi))

    print('\nTable B2 - protocol mapping')
    for p, t_, m in MAP: print(f'  {p:6s} | {t_:20s} | {m}')
    n = sum(o for _, o, _ in out)
    print(f'\nTable B3 - outputs and verdicts. {"All" if n == len(out) else n} of {len(out)} checks pass.')
    for name, ok, d in sorted(out, key=lambda r: int(r[0].split()[0].split('.')[1])): print(('  [PASS] ' if ok else '  [FAIL] ') + name + (f'  ({d})' if d else ''))
    sys.exit(0 if n == len(out) else 1)

if __name__ == '__main__':
    main()
