"""Classical references and grid schemes for step 1, written from their own literature.
This module imports no Relational Lysis module. Standard library only.
Operation convention (RAM, Cook-Reckhow): one operation per addition, subtraction, multiplication, division."""
import math

# the continuum problem: d'Alembert families on the ring [0, 2pi), c = 1
f = lambda s: math.sin(s) + 0.3 * math.cos(2 * s)
g = lambda s: 0.5 * math.sin(3 * s) + 0.2 * math.cos(s)
fp = lambda s: math.cos(s) - 0.6 * math.sin(2 * s)
gp = lambda s: 1.5 * math.cos(3 * s) - 0.2 * math.sin(s)
wave_exact = lambda x, t: f(x - t) + g(x + t)            # d'Alembert
wave_rate = lambda x: -fp(x) + gp(x)                       # u_t at t = 0
u0 = lambda s: math.sin(s) + 0.5 * math.sin(2 * s + 0.4)  # advection data
adv_exact = lambda x, t, c: u0(x - c * t)                  # characteristics


class Ops:
    def __init__(self): self.n = 0


def upwind(u, nu, n, ops):
    """First-order upwind for u_t + c u_x = 0, c > 0, periodic: 3 operations per grid point per step."""
    M = len(u)
    for _ in range(n):
        u = [u[i] - nu * (u[i] - u[i - 1]) for i in range(M)]; ops.n += 3 * M
    return u


def lax_wendroff(u, nu, n, ops):
    """Lax-Wendroff, periodic: 9 operations per grid point per step."""
    M = len(u); a, b = nu / 2, nu * nu / 2
    for _ in range(n):
        u = [u[i] - a * (u[(i + 1) % M] - u[i - 1]) + b * (u[(i + 1) % M] - 2 * u[i] + u[i - 1]) for i in range(M)]
        ops.n += 9 * M
    return u


def leapfrog(up, u, nu, n, ops):
    """Second-order leapfrog for u_tt = c^2 u_xx, periodic, from two levels: 7 operations per grid point per step."""
    M = len(u); s = nu * nu
    for _ in range(n):
        up, u = u, [2 * u[i] - up[i] + s * (u[(i + 1) % M] - 2 * u[i] + u[i - 1]) for i in range(M)]
        ops.n += 7 * M
    return u


def central_rk4(u, v, dx, dt, n, ops):
    """Method of lines: central second difference in space, classical RK4 in time: 40 operations per grid point per step."""
    M = len(u); h = 1.0 / (dx * dx)
    D2 = lambda w: [(w[(i + 1) % M] - 2 * w[i] + w[i - 1]) * h for i in range(M)]
    ax = lambda w, c, z: [w[i] + c * z[i] for i in range(M)]
    for _ in range(n):
        k1u, k1v = v, D2(u)
        k2u, k2v = ax(v, dt / 2, k1v), D2(ax(u, dt / 2, k1u))
        k3u, k3v = ax(v, dt / 2, k2v), D2(ax(u, dt / 2, k2u))
        k4u, k4v = ax(v, dt, k3v), D2(ax(u, dt, k3u))
        u = [u[i] + dt / 6 * (k1u[i] + 2 * k2u[i] + 2 * k3u[i] + k4u[i]) for i in range(M)]
        v = [v[i] + dt / 6 * (k1v[i] + 2 * k2v[i] + 2 * k3v[i] + k4v[i]) for i in range(M)]
        ops.n += 40 * M
    return u


# ---------------- step 2: Poisson's equation -u'' = src on [0, ELL], u(0) = ALPHA, u(ELL) = BETA ----------------
ELL, ALPHA, BETA = math.pi, 0.3, -0.7
src = lambda x: math.sin(x) + 0.5 * math.sin(3 * x + 0.4)
_p = lambda x: math.sin(x) + 0.5 * math.sin(3 * x + 0.4) / 9          # -p'' = src
poisson_exact = lambda x: _p(x) + (ALPHA - _p(0.0)) * (1 - x / ELL) + (BETA - _p(ELL)) * x / ELL
laplace_exact = lambda x: ALPHA + (BETA - ALPHA) * x / ELL


def held_source(x, h):
    """The source held across the two adjacencies of the grid point x: the integral of (h - |y - x|) src(y), exactly."""
    return math.sin(x) * 2 * (1 - math.cos(h)) + 0.5 * math.sin(3 * x + 0.4) * 2 * (1 - math.cos(3 * h)) / 9


def jacobi(G, A, B, n, ops):
    """Jacobi for 2u_i - u_{i-1} - u_{i+1} = G_i with held ends, n sweeps from zero: 3 operations per grid point per sweep."""
    N = len(G); u = [A] + [0.0] * N + [B]
    for _ in range(n):
        u = [A] + [(u[i - 1] + u[i + 1] + G[i - 1]) / 2 for i in range(1, N + 1)] + [B]; ops.n += 3 * N
    return u


def gauss_seidel(G, A, B, n, ops):
    """Gauss-Seidel, n sweeps from zero: 3 operations per grid point per sweep."""
    N = len(G); u = [A] + [0.0] * N + [B]
    for _ in range(n):
        for i in range(1, N + 1):
            u[i] = (u[i - 1] + u[i + 1] + G[i - 1]) / 2
        ops.n += 3 * N
    return u


def sor(G, A, B, tol, cap, ops):
    """Successive over-relaxation with the optimal factor 2/(1 + sin(pi/(N+1))), from zero, until no update exceeds tol:
    6 operations per grid point per sweep. Returns (u, sweeps)."""
    N = len(G); u = [A] + [0.0] * N + [B]; w = 2 / (1 + math.sin(math.pi / (N + 1)))
    for s in range(1, cap + 1):
        big = 0.0
        for i in range(1, N + 1):
            du = w * ((u[i - 1] + u[i + 1] + G[i - 1]) / 2 - u[i]); u[i] += du; big = max(big, abs(du))
        ops.n += 6 * N
        if big <= tol: return u, s
    return u, cap


def thomas(G, A, B, ops):
    """The tridiagonal (Thomas) algorithm for 2u_i - u_{i-1} - u_{i+1} = G_i with held ends: 8N operations in all."""
    N = len(G); d = list(G); d[0] += A; d[-1] += B; ops.n += 2
    cp = [0.0] * N; dp = [0.0] * N; prev_c = prev_d = 0.0
    for i in range(N):
        m = 2.0 + prev_c; cp[i] = -1.0 / m; dp[i] = (d[i] + prev_d) / m; prev_c, prev_d = cp[i], dp[i]; ops.n += 6
    x = [0.0] * N; x[-1] = dp[-1]
    for i in range(N - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]; ops.n += 2
    return [A] + x + [B]


# ---------------- step 3: the heat equation u_t = u_xx on the ring [0, 2pi), data u0 ----------------
heat_exact = lambda x, t: math.sin(x) * math.exp(-t) + 0.5 * math.sin(2 * x + 0.4) * math.exp(-4 * t)   # Fourier modes


def ftcs(u, r, n, ops):
    """Forward time, centred space, periodic: u_i + r (u_{i+1} - 2u_i + u_{i-1}); 5 operations per grid point per step."""
    M = len(u)
    for _ in range(n):
        u = [u[i] + r * (u[(i + 1) % M] - 2 * u[i] + u[i - 1]) for i in range(M)]; ops.n += 5 * M
    return u


def ftcs_half(u, n, ops):
    """Forward time, centred space at r = 1/2, written as (u_{i-1} + u_{i+1}) / 2: 2 operations per grid point per step."""
    M = len(u)
    for _ in range(n):
        u = [(u[i - 1] + u[(i + 1) % M]) / 2 for i in range(M)]; ops.n += 2 * M
    return u


def crank_nicolson(u, r, n, ops):
    """Crank-Nicolson, periodic, with the cyclic tridiagonal system solved by the Thomas algorithm and the
    Sherman-Morrison correction; the factorization and the correction vector are formed once and charged once."""
    M = len(u); a = c = -r / 2; b = 1 + r
    gamma = -b; bb = [b] * M; bb[0] = b - gamma; bb[-1] = b - a * c / gamma; ops.n += 6
    cp = [0.0] * M; inv = [0.0] * M
    for i in range(M):
        m = bb[i] - (a * cp[i - 1] if i else 0.0); inv[i] = 1.0 / m; cp[i] = c * inv[i]; ops.n += 4
    def solve(d):
        dp = [0.0] * M
        for i in range(M):
            dp[i] = (d[i] - (a * dp[i - 1] if i else 0.0)) * inv[i]
        x = [0.0] * M; x[-1] = dp[-1]
        for i in range(M - 2, -1, -1):
            x[i] = dp[i] - cp[i] * x[i + 1]
        return x
    e = [0.0] * M; e[0] = gamma; e[-1] = c; z = solve(e); ops.n += 5 * M
    zden = 1 + z[0] + a * z[-1] / gamma; ops.n += 4
    for _ in range(n):
        d = [(1 - r) * u[i] + (r / 2) * (u[i - 1] + u[(i + 1) % M]) for i in range(M)]; ops.n += 4 * M
        y = solve(d); ops.n += 5 * M
        f = (y[0] + a * y[-1] / gamma) / zden; ops.n += 4
        u = [y[i] - f * z[i] for i in range(M)]; ops.n += 2 * M
    return u


# ---------------- step 4: viscous Burgers u_t + u u_x = nu u_xx on the ring, data u0 ----------------
Phi0 = lambda s: (1 - math.cos(s)) + 0.25 * (math.cos(0.4) - math.cos(2 * s + 0.4))     # the integral of u0 from 0


def hopf_cole(nu, xs, t, N=4096, nmax=200):
    """The Hopf-Cole solution: phi0 = exp(-Phi0 / 2nu), phi = sum_n c_n exp(-nu n^2 t) e^{inx}, u = -2 nu phi_x / phi.
    Returns (u, phi, phi_x) at the points xs; coefficients by the periodic trapezoid rule on N points."""
    ys = [2 * math.pi * j / N for j in range(N)]; f = [math.exp(-Phi0(y) / (2 * nu)) for y in ys]
    a = [math.fsum(f[j] * math.cos(n * ys[j]) for j in range(N)) / N for n in range(nmax)]
    b = [math.fsum(f[j] * math.sin(n * ys[j]) for j in range(N)) / N for n in range(nmax)]
    U, P, PX = [], [], []
    for x in xs:
        p = a[0]; px = 0.0
        for n in range(1, nmax):
            e = math.exp(-nu * n * n * t)
            p += 2 * e * (a[n] * math.cos(n * x) + b[n] * math.sin(n * x)); px += 2 * e * n * (-a[n] * math.sin(n * x) + b[n] * math.cos(n * x))
        U.append(-2 * nu * px / p); P.append(p); PX.append(px)
    return U, P, PX


def burgers_inviscid(x, t):
    """The inviscid solution by characteristics, before the shock: u = u0(xi), xi + t u0(xi) = x (Newton)."""
    xi = x
    for _ in range(60):
        xi -= (xi + t * u0(xi) - x) / (1 + t * (math.cos(xi) + math.cos(2 * xi + 0.4)))
    return u0(xi)


def ftcs_burgers(u, nu, h, dt, n, ops):
    """Conservative central differences, forward in time: u_i - dt/(4h) (u_{i+1}^2 - u_{i-1}^2) + nu dt/h^2 (u_{i+1} - 2u_i + u_{i-1});
    9 operations per grid point per step."""
    M = len(u); a = dt / (4 * h); b = nu * dt / (h * h)
    for _ in range(n):
        q = [v * v for v in u]
        u = [u[i] - a * (q[(i + 1) % M] - q[i - 1]) + b * (u[(i + 1) % M] - 2 * u[i] + u[i - 1]) for i in range(M)]; ops.n += 9 * M
    return u


def rk4_burgers(u, nu, h, dt, n, ops):
    """Method of lines: conservative central differences in space, classical RK4 in time; 44 operations per grid point per step."""
    M = len(u); a = 1 / (4 * h); b = nu / (h * h)
    def rhs(w):
        q = [v * v for v in w]
        return [-a * (q[(i + 1) % M] - q[i - 1]) + b * (w[(i + 1) % M] - 2 * w[i] + w[i - 1]) for i in range(M)]
    for _ in range(n):
        k1 = rhs(u); k2 = rhs([u[i] + dt / 2 * k1[i] for i in range(M)])
        k3 = rhs([u[i] + dt / 2 * k2[i] for i in range(M)]); k4 = rhs([u[i] + dt * k3[i] for i in range(M)])
        u = [u[i] + dt / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(M)]; ops.n += 44 * M
    return u
