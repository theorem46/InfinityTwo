"""Supplement, Appendix G - the withdrawal challenge: the moves that try to keep the continuum, and the continuum ledger.
A defender of the classical method will not concede that it fails without the continuum; each defence is a move that
looks finite and keeps the continuum inside. The criterion: once the continuum is truly withdrawn, a classical method
  (1) fails: it reaches for a withdrawn object (a derivative, a limit, a real magnitude, the completed collection of
      points, or a transcendental function evaluated by its series); or
  (2) depends on something the problem does not fix (a step ratio, a starting rule, a sweep count, a relaxation factor,
      a series order, a truncation), justified only by a limit; or
  (3) becomes the reading: at the value the boundary forces it returns the reading exactly.
There is no fourth outcome: no move matches the finite answer except where it has become the reading.
Ground truth is the finite answer in exact arithmetic. Every move is run in exact arithmetic where the move permits it;
moves that cannot be run without the continuum are run against a stand-in that refuses it.
Part 1 builds the continuum ledger from the classical resolutions of Appendix A. Standard library only."""
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import ast, inspect, itertools, math, random, sys
from fractions import Fraction as F
import wave_core as W
import elliptic_core as E
import exchange_core as X
import A_withdrawal as AW
import classical as Cl

TRANSCENDENTAL = {'exp', 'log', 'sin', 'cos', 'sqrt'}
out = []
def chk(name, ok, detail=''): out.append((name, bool(ok), detail))

class Recorder(AW.Continuum):
    """The continuum stand-in of Appendix A, recording every object a resolution reaches instead of refusing it."""
    def __init__(self): super().__init__(); self.reached = set()
    def _need(self, obj): self.reached.add(obj)

class Refuser:
    """A stricter stand-in for the moves of Part 2: refuses the objects of Appendix A and transcendental functions."""
    def __init__(self, withdrawn): self.w = set(withdrawn)
    def need(self, *objs):
        for o in objs:
            if o in self.w: raise AW.Withdrawn(o)
ALL = AW.OBJECTS + ['transcendental functions (series)']

def method_transcendentals(fn):
    """Transcendental functions named in the resolution's own source (not in the data it is handed)."""
    tree = ast.parse(inspect.getsource(fn).strip() if not inspect.getsource(fn).startswith(' ') else 'if 1:\n' + inspect.getsource(fn))
    return sorted({n.attr for n in ast.walk(tree) if isinstance(n, ast.Attribute) and isinstance(n.value, ast.Name) and n.value.id == 'math' and n.attr in TRANSCENDENTAL})

def method_integrals(fn):
    return any(isinstance(n, ast.Attribute) and n.attr == 'integral' for n in ast.walk(ast.parse(inspect.getsource(fn))))

# ---------------- exact helpers ----------------
def avg(u): M = len(u); return [(u[i - 1] + u[(i + 1) % M]) / 2 for i in range(M)]

def solve(A, b):
    """Gaussian elimination in exact arithmetic (independent of the cores)."""
    n = len(b); A = [list(r) + [b[i]] for i, r in enumerate(A)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0); A[c], A[p] = A[p], A[c]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c] / A[c][c]; A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [A[i][n] / A[i][i] for i in range(n)]

def matmul(P, R):
    n, m, q = len(P), len(R), len(R[0])
    return [[sum(P[i][t] * R[t][j] for t in range(m) if P[i][t]) for j in range(q)] for i in range(n)]

def matpow(P, k):
    n = len(P); Rk = [[F(int(i == j)) for j in range(n)] for i in range(n)]
    while k:
        if k & 1: Rk = matmul(Rk, P)
        P = matmul(P, P); k >>= 1
    return Rk

# ---------------- Part 2: the moves, use case by use case ----------------
def advection_moves(rng):
    M = 12; V = [F(rng.randint(-30, 30)) for _ in range(M)]; k = 6
    reading = [V[(i - k) % M] for i in range(M)]                           # one adjacency per stage (Appendix B)
    r, _ = W.advect_read([2 * i + 1 for i in range(M)], V, 2, 1, k)
    assert sorted(((a - 1) / 2 % M, c) for a, c in r) == sorted((F(i), reading[i]) for i in range(M))
    def upwind(nu):
        u = list(V)
        for _ in range(int(k / nu)): u = [u[i] - nu * (u[i] - u[i - 1]) for i in range(M)]
        return u
    def laxw(nu):
        u = list(V)
        for _ in range(int(k / nu)): u = [u[i] - nu / 2 * (u[(i + 1) % M] - u[i - 1]) + nu * nu / 2 * (u[(i + 1) % M] - 2 * u[i] + u[i - 1]) for i in range(M)]
        return u
    def spectral(C):
        C.need('transcendental functions (series)', 'rendered real magnitudes')       # the shift by Fourier modes needs e^{i theta}
    return reading, [
        ('Discretize: upwind', 'the Courant number, a real ratio justified by the limit', upwind, [F(1, 4), F(1, 2), F(3, 4), F(1)], F(1)),
        ('Discretize: Lax-Wendroff', 'the Courant number', laxw, [F(1, 2), F(1)], F(1)),
        ('Shift by Fourier modes', 'e^{i n x}: a transcendental function, evaluated by its series', spectral, None, None)]

def wave_moves(rng):
    M = 8; V = [F(rng.randint(-30, 30)) for _ in range(M)]; V1 = [F(rng.randint(-30, 30)) for _ in range(M)]; k = 4
    reading = W.wave_read(W.wave_split(V, V1), k)[0]
    def leapfrog(nu):
        steps = int(k / nu); up, u = list(V), [V[i] + nu * (V1[i] - V[i]) for i in range(M)]     # the defender's starting rule
        for _ in range(steps - 1):
            up, u = u, [2 * u[i] - up[i] + nu * nu * (u[(i + 1) % M] - 2 * u[i] + u[i - 1]) for i in range(M)]
        return u
    def rk4(dt):
        u = list(V); v = [V1[i] - V[i] for i in range(M)]                    # the defender's rate: a first difference
        D2 = lambda w: [w[(i + 1) % M] - 2 * w[i] + w[i - 1] for i in range(M)]
        for _ in range(int(k / dt)):
            a1, b1 = v, D2(u)
            a2, b2 = [v[i] + dt / 2 * b1[i] for i in range(M)], D2([u[i] + dt / 2 * a1[i] for i in range(M)])
            a3, b3 = [v[i] + dt / 2 * b2[i] for i in range(M)], D2([u[i] + dt / 2 * a2[i] for i in range(M)])
            a4, b4 = [v[i] + dt * b3[i] for i in range(M)], D2([u[i] + dt * a3[i] for i in range(M)])
            u = [u[i] + dt / 6 * (a1[i] + 2 * a2[i] + 2 * a3[i] + a4[i]) for i in range(M)]
            v = [v[i] + dt / 6 * (b1[i] + 2 * b2[i] + 2 * b3[i] + b4[i]) for i in range(M)]
        return u
    def chebyshev(_):
        T = [[1], [0, 1]]; U = [[1], [0, 2]]                                    # T_n, U_n coefficients in the averaging operator
        while len(T) <= k:
            T.append([2 * a for a in [0] + T[-1]]); T[-1] = [x - (T[-3][j] if j < len(T[-3]) else 0) for j, x in enumerate(T[-1])]
            U.append([2 * a for a in [0] + U[-1]]); U[-1] = [x - (U[-3][j] if j < len(U[-3]) else 0) for j, x in enumerate(U[-1])]
        def apply(coef, w):
            acc = [F(0)] * M; p = list(w)
            for c in coef:
                acc = [acc[i] + c * p[i] for i in range(M)]; p = avg(p)
            return acc
        AV = avg(V); r1 = apply(T[k], V); r2 = apply(U[k - 1], [V1[i] - AV[i] for i in range(M)])
        return [r1[i] + r2[i] for i in range(M)]
    def stagepower(_):
        Avg = [[F(1, 2) if j in ((i - 1) % M, (i + 1) % M) else F(0) for j in range(M)] for i in range(M)]
        S = [[2 * Avg[i][j] for j in range(M)] + [F(-int(i == j)) for j in range(M)] for i in range(M)] + \
            [[F(int(i == j)) for j in range(M)] + [F(0)] * M for i in range(M)]
        Pk = matpow(S, k - 1); col = matmul(Pk, [[x] for x in V1 + V])
        return [col[i][0] for i in range(M)]
    def dalembert_integral(C):
        C.need('the limit (continuation, R1)', 'the completed collection of points')    # the integral of the rate
    return reading, [
        ('Discretize: leapfrog', 'the Courant number, and a starting rule for the first level', leapfrog, [F(1, 2), F(1)], F(1)),
        ('Method of lines + RK4', 'the time step, and the rate rendered from the data', rk4, [F(1, 2), F(1, 4)], None),
        ("d'Alembert with the integral of the rate", 'the integral: a limit over the completed points', dalembert_integral, None, None),
        ('Chebyshev polynomials of the averaging operator', 'none: a finite path through the same boundary', chebyshev, [None], None),
        ('Powers of the stage matrix, by repeated squaring', 'none: a finite path through the same boundary', stagepower, [None], None)]

def elliptic_moves(rng):
    N = 8; A, B = rng.randint(-20, 20), rng.randint(-20, 20); G = [rng.randint(-15, 15) for _ in range(N)]
    reading = E.held_read(N, A, B, G)[0]
    def sweeps(kind, n, w=F(1)):
        u = [F(A)] + [F(0)] * N + [F(B)]
        for _ in range(n):
            if kind == 'jacobi': u = [u[0]] + [(u[i - 1] + u[i + 1] + G[i - 1]) / 2 for i in range(1, N + 1)] + [u[-1]]
            else:
                for i in range(1, N + 1): u[i] = u[i] + w * ((u[i - 1] + u[i + 1] + G[i - 1]) / 2 - u[i])
        return u
    def thomas(_):
        Mx = [[F(2) if i == j else F(-1) if abs(i - j) == 1 else F(0) for j in range(N)] for i in range(N)]
        b = [F(g) for g in G]; b[0] += A; b[-1] += B
        return [F(A)] + solve(Mx, b) + [F(B)]
    def energy(_):
        """The discrete Dirichlet energy (P2 Def 11.2) with the source: the reading is its unique minimiser with the ends held."""
        En = lambda u: sum((u[i + 1] - u[i]) ** 2 for i in range(N + 1)) / 2 - sum(G[i - 1] * u[i] for i in range(1, N + 1))
        for _ in range(20):
            e = [F(0)] + [F(rng.randint(-5, 5), rng.randint(1, 4)) for _ in range(N)] + [F(0)]
            w = [reading[i] + e[i] for i in range(N + 2)]
            if En(w) - En(reading) != sum((e[i + 1] - e[i]) ** 2 for i in range(N + 1)) / 2: return None
        return reading
    def green_integral(C):
        C.need('the limit (continuation, R1)', 'the completed collection of points')
    return reading, [
        ('Iterate: Jacobi', 'the sweep count; exact only in the limit of sweeps', lambda n: sweeps('jacobi', n), [10, 50, 200], None),
        ('Iterate: Gauss-Seidel', 'the sweep count', lambda n: sweeps('gs', n), [10, 50, 200], None),
        ('Iterate: SOR', 'the relaxation factor (the optimal one is transcendental) and the sweep count', lambda w: sweeps('gs', 60, w), [F(1), F(3, 2), F(7, 4)], None),
        ("Green's function", 'the integral over the completed points', green_integral, None, None),
        ('Eliminate: the tridiagonal (Thomas) solve', 'none: a finite path through the same boundary', thomas, [None], None),
        ('Minimise the Dirichlet energy (P2 Def 11.2)', 'none: a finite path through the same boundary', energy, [None], None)]

def heat_moves(rng):
    M = 10; V = [F(rng.randint(-30, 30)) for _ in range(M)]; k = 4
    reading = X.heat_read(V, k)[0]
    def ftcs(r):
        u = list(V)
        for _ in range(int(F(k, 2) / r)): u = [u[i] + r * (u[(i + 1) % M] - 2 * u[i] + u[i - 1]) for i in range(M)]
        return u
    def cn(r):
        Mx = [[(1 + r) if i == j else (-r / 2 if j in ((i - 1) % M, (i + 1) % M) else F(0)) for j in range(M)] for i in range(M)]
        u = list(V)
        for _ in range(int(F(k, 2) / r)):
            u = solve(Mx, [(1 - r) * u[i] + r / 2 * (u[i - 1] + u[(i + 1) % M]) for i in range(M)])
        return u
    def paths(_):
        acc = [F(0)] * M
        for steps in itertools.product((-1, 1), repeat=k):
            d = sum(steps)
            for i in range(M): acc[i] += V[(i - d) % M]
        return [a / 2 ** k for a in acc]
    def power(_):
        P = [[F(1, 2) if j in ((i - 1) % M, (i + 1) % M) else F(0) for j in range(M)] for i in range(M)]
        col = matmul(matpow(P, k), [[v] for v in V]); return [c[0] for c in col]
    def kernel(C):
        C.need('transcendental functions (series)', 'the limit (continuation, R1)', 'the completed collection of points')
    return reading, [
        ('Discretize: FTCS', 'the step ratio r, and a step restriction r <= 1/2 the equation does not supply', ftcs, [F(1, 8), F(1, 4), F(1, 2)], F(1, 2)),
        ('Discretize: Crank-Nicolson', 'the step ratio r', cn, [F(1, 2), F(1)], None),
        ('The heat kernel', 'exp: a transcendental function, and the integral over the completed points', kernel, None, None),
        ('Enumerate every path of k transfers', 'none: a finite path through the same boundary', paths, [None], None),
        ('Powers of the exchange matrix, by repeated squaring', 'none: a finite path through the same boundary', power, [None], None)]

def viscous_moves(rng):
    M = 8; phi0 = [F(rng.randint(1, 60)) for _ in range(M)]; k = 5
    reading = X.viscous_read(phi0, k)[0]
    PH = [F(round(1000 * Cl.Phi0((2 * i + 1) * math.pi / M)), 1000) for i in range(M)]; nu = F(1, 2)
    def taylor(n):
        """The potential exp(-Phi/(2 nu)) evaluated by its series to order n, in exact ratios, then read as the boundary."""
        z = [-p / (2 * nu) for p in PH]
        return X.viscous_read([sum(zz ** j / math.factorial(j) for j in range(n + 1)) for zz in z], k)[0]
    def stepped(_):
        s = [phi0[(i + 1) % M] / phi0[(i - 1) % M] for i in range(M)]
        for _ in range(k): s = [s[i - 1] * (1 + s[(i + 1) % M]) / (1 + s[i - 1]) for i in range(M)]
        return s
    def burgers_scheme(h):
        u = [F(round(10 * Cl.u0((2 * i + 1) * math.pi / M)), 10) for i in range(M)]; dt = h * h / 4
        for _ in range(8): u = [u[i] - dt / (4 * h) * (u[(i + 1) % M] ** 2 - u[i - 1] ** 2) + nu * dt / (h * h) * (u[(i + 1) % M] - 2 * u[i] + u[i - 1]) for i in range(M)]
        return u
    def hopf_cole(C):
        C.need('transcendental functions (series)', 'the limit (continuation, R1)', 'the completed collection of points', 'the derivative')
    return reading, [
        ('Hopf-Cole', 'exp and log, the heat-kernel integral, and the derivative', hopf_cole, None, None),
        ('Evaluate exp by its series in exact ratios', 'the series order: each order is a different potential', taylor, [4, 8, 16], None),
        ('Discretize the velocity equation', 'the spacing h = 2 pi / M, a real magnitude the defender must round', burgers_scheme, [F(3, 4), F(4, 5)], None),
        ('Step the ratio by the composition identity', 'none: a finite path through the same boundary', stepped, [None], None)]

# ---------------- run ----------------
def classify(reading, run, params, forced):
    """Returns (outcome, detail). Outcome 1: refuses under withdrawal. Otherwise the answers at every parameter are compared with the reading."""
    if params is None:
        try: run(Refuser(ALL)); return 0, 'completed under withdrawal'
        except AW.Withdrawn as e: return 1, f'fails: {e}'
    answers = [(p, run(p)) for p in params]
    hits = [p for p, a in answers if a == reading]
    if params == [None]:
        return (3, 'equals the reading exactly') if hits else (0, 'differs')
    distinct = len({tuple(a) if a is not None else None for _, a in answers}) == len(answers)
    if forced is not None and hits == [forced] and distinct:
        return 2, f'moves with the parameter; equals the reading only at {forced}, where it has become the reading (outcome 3)'
    if not hits and distinct:
        return 2, 'moves with the parameter; equals the reading at none'
    return 0, f'unexpected: matches at {hits}'

def main():
    rng = random.Random(20261223)
    # ---------- Part 1: the continuum ledger, from the classical resolutions of Appendix A ----------
    print('Table G1 - the continuum ledger: what each classical resolution cannot stand without, and what the boundary needs')
    print(f"  {'use case':10s} {'continuum objects reached':78s} {'transcendental':16s} {'boundary items'}")
    ledger = {}
    for eq, fn in (('advection', AW.classical_advection), ('wave', AW.classical_wave), ('laplace', AW.classical_laplace),
                   ('poisson', AW.classical_poisson), ('heat', AW.classical_heat), ('viscous', AW.classical_viscous)):
        R = Recorder(); fn(R); objs = [o for o in AW.OBJECTS if o in R.reached]
        integral = method_integrals(fn); tr = method_transcendentals(fn)
        items = sorted({i for _, _, its in AW.GAINED[eq] for i in its})
        ledger[eq] = (objs, integral, tr, items)
        label = ', '.join(o.split(' (')[0] for o in objs) + ('; the integral' if integral else '')
        print(f"  {eq:10s} {label:78s} {', '.join(tr) or '-':16s} {', '.join(items)}")
    chk('G.1 every classical resolution reaches the derivative, the limit, real magnitudes and the completed points', all(len(v[0]) == 4 for v in ledger.values()))
    chk('G.1 the integral enters at the wave, Poisson, heat and viscous rungs; transcendental functions at heat and viscous Burgers',
        {e for e, v in ledger.items() if v[1]} == {'wave', 'poisson', 'heat', 'viscous'} and {e for e, v in ledger.items() if v[2]} == {'heat', 'viscous'},
        'heat: ' + ', '.join(ledger['heat'][2]) + '; viscous: ' + ', '.join(ledger['viscous'][2]))
    banned = {'derivative', 'limit', 'integral', 'real', 'function', 'points'}
    chk('G.1 no boundary item at any rung is a continuum object: counts, positions and the stage only', all(not (set(v[3]) & banned) for v in ledger.values()),
        '; '.join(f"{e}: {', '.join(v[3])}" for e, v in ledger.items()))

    # ---------- Part 2: the moves ----------
    expected = {'Discretize: upwind': 2, 'Discretize: Lax-Wendroff': 2, 'Shift by Fourier modes': 1, 'Discretize: leapfrog': 2,
                'Method of lines + RK4': 2, "d'Alembert with the integral of the rate": 1, 'Chebyshev polynomials of the averaging operator': 3,
                'Powers of the stage matrix, by repeated squaring': 3, 'Iterate: Jacobi': 2, 'Iterate: Gauss-Seidel': 2, 'Iterate: SOR': 2,
                "Green's function": 1, 'Eliminate: the tridiagonal (Thomas) solve': 3, 'Minimise the Dirichlet energy (P2 Def 11.2)': 3,
                'Discretize: FTCS': 2, 'Discretize: Crank-Nicolson': 2, 'The heat kernel': 1, 'Enumerate every path of k transfers': 3,
                'Powers of the exchange matrix, by repeated squaring': 3, 'Hopf-Cole': 1, 'Evaluate exp by its series in exact ratios': 2,
                'Discretize the velocity equation': 2, 'Step the ratio by the composition identity': 3}
    print('\nTable G2 - the moves: where the continuum hides, and the outcome once it is withdrawn (exact arithmetic)')
    print(f"  {'use case':10s} {'move':50s} {'outcome':8s} {'where the continuum hides / what was measured'}")
    tally = {1: 0, 2: 0, 3: 0}; no_fourth = True; n_moves = 0
    for case, builder in (('advection', advection_moves), ('wave', wave_moves), ('elliptic', elliptic_moves), ('heat', heat_moves), ('viscous', viscous_moves)):
        reading, moves = builder(rng)
        for name, hides, run, params, forced in moves:
            oc, det = classify(reading, run, params, forced); n_moves += 1
            if oc in tally: tally[oc] += 1
            no_fourth = no_fourth and oc in (1, 2, 3)
            print(f"  {case:10s} {name:50s} {oc:^8d} {hides}; {det}")
            chk(f'G.2 {case}: {name}: outcome {expected[name]}', oc == expected[name], det)
    chk('G.3 there is no fourth outcome: every move fails, depends on what the problem does not fix, or becomes the reading', no_fourth and n_moves > 0,
        f'{n_moves} moves: {tally[1]} fail, {tally[2]} depend on an unfixed parameter, {tally[3]} become the reading')

    # step restriction: FTCS beyond r = 1/2 leaves the capacity fixed by the asserted counts
    M = 10; V = [F(rng.randint(-30, 30)) for _ in range(M)]; u = list(V)
    for _ in range(20): u = [u[i] + 1 * (u[(i + 1) % M] - 2 * u[i] + u[i - 1]) for i in range(M)]
    chk('G.4 FTCS at r = 1 leaves the capacity fixed by the asserted counts: the step restriction is a rule the equation does not supply', max(map(abs, u)) > max(map(abs, V)),
        f'max count {float(max(map(abs, u))):.3g} against {max(map(abs, V))} asserted')
    # the series move: low orders do not even give a potential
    PH = [F(round(1000 * Cl.Phi0((2 * i + 1) * math.pi / 8)), 1000) for i in range(8)]
    low = [sum((-p * 5) ** j / math.factorial(j) for j in range(4)) for p in PH]       # nu = 1/10, order 3
    chk('G.4 exp by its series at a low order is not even a potential: some count is not positive, and the reading refuses it', any(x <= 0 for x in low))

    # ---------- Part 3: our own classical stand-ins, named ----------
    print('\nTable G3 - the truncations inside this archive\'s own classical stand-ins (floating point, as the classical methods compute)')
    t = 1.0; x0 = 0.3
    def kernel(z, m): return math.fsum(math.exp(-(z + 2 * math.pi * j) ** 2 / (4 * t)) for j in range(-m, m + 1)) / math.sqrt(4 * math.pi * t)
    def simpson(f, n): h = 2 * math.pi / n; return h / 3 * (f(0) + f(2 * math.pi) + 4 * math.fsum(f((2 * j - 1) * h) for j in range(1, n // 2 + 1)) + 2 * math.fsum(f(2 * j * h) for j in range(1, n // 2)))
    rows = []
    vals = [simpson(lambda y: kernel(x0 - y, m) * Cl.u0(y), 2000) for m in (0, 1, 2, 3)]
    rows.append(('heat kernel images m (A uses 3)', 'm = 0, 1, 2, 3', vals))
    vals = [simpson(lambda y: kernel(x0 - y, 3) * Cl.u0(y), n) for n in (4, 6, 8, 2000)]
    rows.append(('Simpson nodes n (A uses 2000)', 'n = 4, 6, 8, 2000', vals))
    vals = [Cl.hopf_cole(0.1, [x0], 0.5, N=1024, nmax=m)[0][0] for m in (5, 10, 20, 200)]
    rows.append(('Hopf-Cole modes (F uses 200)', 'modes = 5, 10, 20, 200', vals))
    for name, ps, vs in rows:
        print(f"  {name:34s} {ps:24s} " + '  '.join(f'{v:.15f}' for v in vs))
    chk('G.5 each truncation in this archive\'s classical stand-ins moves the classical answer; nothing in the problem fixes it',
        all(max(vs) - min(vs) > 1e-6 * max(map(abs, vs)) for _, _, vs in rows), 'the values chosen in A and F only exceed floating-point precision')

    n = sum(o for _, o, _ in out)
    print(f'\nTable G4 - outputs and verdicts. {"All" if n == len(out) else n} of {len(out)} checks pass.')
    for name, ok, d in sorted(out, key=lambda r: int(r[0].split()[0].split('.')[1])): print(('  [PASS] ' if ok else '  [FAIL] ') + name + (f'  ({d})' if d else ''))
    sys.exit(0 if n == len(out) else 1)

if __name__ == '__main__':
    main()
