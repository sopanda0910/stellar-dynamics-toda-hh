# The shared library `todahh/` and the test suite

This section documents every module of `todahh/` and every test in `tests/`: what the
code is for, which scripts use it, the physics and mathematics it implements (derived
far enough that you can redo it at a whiteboard), the functions you call, the numerical
choices, and the known limitations. Numbers quoted come from the code, its docstrings
or `PLAN.md`; where those disagree it is said so explicitly.

Conventions used throughout the code (and here):

- Phase-space point $w = (x, y, p_x, p_y)$; arrays have this as their *trailing* axis
  (or leading axis of length 4 in `toda_torus.py`, see there).
- $\Phi_{HH} = \tfrac12(x^2+y^2) + x^2y - \tfrac13 y^3$,
  $\Phi_T = \tfrac1{24}\left[e^{2y+2\sqrt3x} + e^{2y-2\sqrt3x} + e^{-4y}\right] - \tfrac18$,
  $\Delta = \Phi_{HH} - \Phi_T$.
- Surface of section: $x = 0$, $p_x > 0$, plotted in $(y, p_y)$ (same as `FrontiersPython`).
- Two integrators are used for two jobs: the fixed-step symplectic Yoshida-4 scheme
  (`fastint.py`) for many orbits at once (chaos maps, long orbits), and SciPy's adaptive
  DOP853 at rtol $10^{-11}$–$10^{-12}$ (`orbits.py`, `periodic.py`, `freq.py`,
  `toda_torus.py`) where a single orbit must be accurate.

Dependency picture:

```
potentials ──► fastint ──► grid ──► sea
     │            ▲          ▲
     │            └─ family ─┴─ harmonics          (new potentials register into the
     ├──► orbits, freq, periodic (uses grid)        POTENTIALS / HESSIANS dictionaries)
     └──► toda_torus
gustavson  (self-contained polynomial algebra)
plotstyle  (matplotlib only)
```

---

## 1. `potentials.py` — the two potentials, $\Delta$ and Hénon's integral

**Used by:** everything. Directly imported in `compare_integrals`, `harmonic_channels`,
`islands_compare`, `loop_chains`, `make_data`, `orbit_gallery`, `orbits3d`, `resonances`,
`sos_compare`, `stability_compare`, `toda_J_table`, `toda_actions`, `toda_section_nodes`,
`truncation_onset`; `todahh/__init__.py` re-exports the main names.

### Physics

**Toda.** The 3-particle periodic Toda lattice, $H = \sum_i p_i^2/2 + \sum_i e^{q_i - q_{i+1}}$,
after removing the centre-of-mass motion and rescaling, becomes a particle in the plane in
$\Phi_T$ above. Write $\Phi_T = \sum_{j=1}^3 e^{u_j}/24 - 1/8$ with $u_j = \mathbf d_j\cdot(x,y)$,
$\mathbf d_1 = (2\sqrt3, 2)$, $\mathbf d_2 = (-2\sqrt3, 2)$, $\mathbf d_3 = (0,-4)$: three
identical exponential walls at 120° to each other, $|\mathbf d_j| = 4$. Hence the 3-fold
($C_{3v}$) symmetry shared with HH. $\Phi_T$ grows without bound in every direction, so
Toda orbits are bound at every energy.

**Why HH is "Toda + small".** Expand $e^{u} = 1 + u + u^2/2 + u^3/6 + \dots$. Since
$\sum_j \mathbf d_j = 0$ the linear term vanishes; the constant $3/24$ cancels the $-1/8$;
$\sum_j u_j^2 = 24(x^2+y^2)$ gives $\tfrac12(x^2+y^2)$; and the cubic sum gives exactly
$x^2y - y^3/3$. So $\Phi_T = \Phi_{HH} + O(r^4)$ and $\Delta = O(r^4)$. More precisely
(see `harmonics.py`) the quartic part is purely central, $\Delta = -r^4/2 + O(r^5)$.
Because $r^2 \sim E$, $\Delta \sim E^2$ while the potentials themselves are $\sim E$: the
relative perturbation grows like $E$.

**Hénon's integral.** Toda has a second integral, cubic in the momenta (Hénon 1974):

$$
I = 8p_x(p_x^2 - 3p_y^2) + (p_x + \sqrt3 p_y)\,b + (p_x - \sqrt3 p_y)\,a - 2p_x\,c,
\qquad a = e^{2y+2\sqrt3x},\ b = e^{2y-2\sqrt3x},\ c = e^{-4y}.
$$

Useful facts you can check by hand:

- *Small-amplitude meaning.* Expanding $a, b, c$ to first order, the terms linear in $p$
  give $p_x(a+b-2c) + \sqrt3p_y(b-a) \approx 12(yp_x - xp_y) = -12L$; the cubic
  momentum term is higher order. So $I \approx -12L$, a deformed angular momentum
  (PLAN: "to leading order $I \approx -12L$"). This is why $I$ labels tori from the
  counter-clockwise loop orbit to the clockwise one.
- *On the section $x=0$*: $a=b=e^{2y}$, so $I = p_x[8(p_x^2 - 3p_y^2) + 2(e^{2y} - e^{-4y})]$
  (used in `toda_torus.section_point_EI`).
- $I$ is odd under $(p_x,p_y)\to-(p_x,p_y)$ (time reversal flips its sign).

### Functions

| Function | Returns |
|---|---|
| `phi_hh(x, y)`, `phi_toda(x, y)` | potential values (vectorised) |
| `force_hh(x, y)`, `force_toda(x, y)` | $(F_x, F_y) = -\nabla\Phi$; HH: $(-x(1+2y),\ -y - x^2 + y^2)$; Toda: $(-\sqrt3(a-b)/12,\ -(a+b-2c)/12)$ |
| `henon_integral(w)` | $I(w)$, $w$ of shape `(..., 4)` |
| `delta_phi(x, y)` | $\Delta$ |
| `energy(w, phi)` | $\tfrac12|p|^2 + \Phi$ |
| `make_rhs(force)` | `rhs(t, w)` for `solve_ivp` |
| `POTENTIALS` | dict `name -> (phi, force)`; `"toda"`, `"hh"` built in, others added by `family.register` |
| `E_ESCAPE_HH` | $1/6$, the HH saddle energy (saddles at $(0,1)$ and its two rotations) |

`_toda_exps(x, y)` returns $(a, b, c)$ and is reused by `fastint`, `toda_torus`, `harmonics`.

### Pitfalls

- `POTENTIALS` is a *mutable global registry*; `family.register` inserts into it at run
  time. A script that uses `"toda5"` etc. must call `register` first (in every worker
  process when using `multiprocessing`).

---

## 2. `fastint.py` — vectorised symplectic integrator, tangent map, SALI/mLCE, section crossings

**Used by:** `grid.py` (every chaos map), `make_data` (16 long orbits × $T=10^5$),
`compare_integrals`, `islands_compare`, `loop_chains`, `truncation_onset`; `family.py`
and `harmonics.py` register Hessians into `fastint.HESSIANS`.

**Design.** All $N$ orbits are numpy arrays of shape `(2, N)` and advance in lock-step with
the same fixed $dt$, so Python overhead is paid once per step, not once per orbit
(PLAN: ~2.5k orbits × $T=2000$ in ~40 s).

### 2.1 Yoshida 4th-order symplectic integration

Split $H = T(p) + V(q)$. Each piece alone is exactly solvable:
drift $q \leftarrow q + \tau p$ (flow of $T$), kick $p \leftarrow p + \tau F(q)$ (flow of $V$).
Each is an exact Hamiltonian flow, hence a symplectic map (a shear, area-preserving in
each $(q_i, p_i)$ pair). Leapfrog, drift($\tau/2$)–kick($\tau$)–drift($\tau/2$), is
symplectic, time-reversible and 2nd order. Yoshida (1990) composes three leapfrogs with
steps $w_1\,dt,\ w_0\,dt,\ w_1\,dt$,

$$
w_1 = \frac{1}{2 - 2^{1/3}} = 1.35121,\qquad w_0 = -\frac{2^{1/3}}{2 - 2^{1/3}} = -1.70241,
$$

chosen so that $2w_1 + w_0 = 1$ (consistency) and $2w_1^3 + w_0^3 = 0$ (the 3rd-order error
term of the symmetric composition cancels; symmetry kills the even orders, so the result
is 4th order). Merging adjacent half-drifts gives 4 drifts and 3 kicks:

- drifts `_C` $= (w_1/2,\ (w_0+w_1)/2,\ (w_0+w_1)/2,\ w_1/2) = (0.6756, -0.1756, -0.1756, 0.6756)$,
- kicks `_D` $= (w_1, w_0, w_1)$.

Note the negative substep: Yoshida-4 steps backwards in the middle. Cost: 3 force
evaluations per step.

**Why symplectic matters for long runs.** A symplectic one-step map is (to all orders in
$dt$, up to exponentially small terms) the exact time-$dt$ flow of a nearby "shadow"
Hamiltonian $\tilde H = H + O(dt^4)$. Consequences: (i) the energy error stays bounded
and oscillates, with no secular drift, over times exponentially long in $1/dt$; (ii)
phase-space area is preserved exactly, so the integrator cannot create artificial
attractors or dissipation that would shrink islands or let regular orbits spiral into
the chaotic sea; (iii) KAM tori, islands and cantori of $\tilde H$ are those of $H$
displaced by $O(dt^4)$. A non-symplectic method (e.g. RK4) at the same cost has a
secular energy drift, fatal for $T = 10^5$ runs and for stickiness statistics.
Measured: $dt = 0.02 \Rightarrow |\Delta E| \lesssim 10^{-8}$ (PLAN); the test uses
$dt = 0.01$ and demands $|\Delta E| < 10^{-9}$ over $T=200$, consistent with $dt^4$ scaling
($2^4 = 16$).

### 2.2 Tangent map: deviation vectors of the *discrete* map

A deviation $\delta w = (\delta q, \delta p)$ obeys the linearised equations
$\dot{\delta q} = \delta p$, $\dot{\delta p} = -\mathsf H(q)\,\delta q$ with
$\mathsf H = \nabla\nabla\Phi$ the Hessian. Instead of integrating these separately, `_step`
pushes $\delta w$ through the *linearisation of each substep*:
drift $\delta q \leftarrow \delta q + c\,dt\,\delta p$; kick
$\delta p \leftarrow \delta p - d\,dt\,\mathsf H(q)\,\delta q$, with $\mathsf H$ evaluated at the
same $q$ as the kick. This is the exact Jacobian of the numerical map, so it is itself
symplectic, and the Lyapunov exponents computed are those of the map actually iterated
(standard practice with symplectic schemes). Hessians:

- HH: $(\Phi_{xx}, \Phi_{xy}, \Phi_{yy}) = (1+2y,\ 2x,\ 1-2y)$;
- Toda: $((a+b)/2,\ \sqrt3(a-b)/6,\ (a+b+4c)/6)$.

Both are checked against finite differences of the forces only indirectly (Toda/HH
forces in `test_potentials.py`, family/harmonic Hessians in `test_family.py` and
`test_harmonics.py`); the two hard-coded ones here are not tested directly but are easy
to verify by hand from the formulas above.

### 2.3 SALI and the finite-time mLCE

Two deviation vectors start as a random orthonormal pair (seeded RNG, Gram–Schmidt).
Every `renorm_every = 10` steps:

1. record $\ln\|u_1\|$ into `log_growth`, then normalise both vectors to unit length;
2. $\text{SALI} = \min(\|\hat u_1 + \hat u_2\|, \|\hat u_1 - \hat u_2\|)$ (Skokos 2001);
3. update the running minimum `sali_min` and the first time `t_chaos` with SALI $< 10^{-8}$.

The finite-time maximal Lyapunov exponent is
$\text{mLCE}(t) = \frac1t \sum \ln\|u_1\|$ over all renormalisations.

**Why SALI → 0 for chaotic orbits.** Any generic deviation vector grows like
$e^{\lambda_1 t}$ and turns towards the most unstable direction. Two different vectors
both align with it, so after normalisation $\hat u_1 \to \pm \hat u_2$ and one of
$\|\hat u_1 \pm \hat u_2\|$ goes to zero, like $e^{-(\lambda_1 - \lambda_2)t}$. In a 2-dof
Hamiltonian system the spectrum is $(\lambda_1, 0, 0, -\lambda_1)$, so $\text{SALI} \sim
e^{-\lambda_1 t}$. **For regular orbits** the deviation vectors are attracted to the
2D tangent space of the torus, where they grow only linearly (the shear from the
dependence of frequencies on actions); they generically end up in *different*
directions within that plane, so SALI fluctuates about a positive value.

**The $10^{-8}$ threshold** (`SALI_CHAOS`, used by `grid.py` and by `plotstyle`). Regular
orbits keep SALI typically $\gtrsim 10^{-4}$ (the Toda test orbit: `sali_min` $> 10^{-4}$
at $T=1000$), so $10^{-8}$ is far from regular values yet reachable: with sea Lyapunov
exponents $\lambda \approx 0.03$–$0.12$ (PLAN), $e^{-\lambda t} = 10^{-8}$ needs
$t \approx 18/\lambda \approx 150$–$600$. An orbit that is chaotic but sticky (spends a long
time near an island) has a much smaller effective $\lambda$ in that period and may not
reach $10^{-8}$ by $t_\text{end}$: hence the documented $T$-dependence of the regular
fraction (E=1/8: 0.67 at T=500 → 0.45 at T=2000). The classification is "chaotic **by
time $t_\text{end}$**", a lower bound on the chaotic set.

**Underflow guard.** Once SALI $< 10^{-12}$, $u_2$ is re-orthogonalised against $u_1$ so that it
keeps measuring instead of collapsing to round-off; `sali_min` keeps the recorded minimum.

**mLCE for regular orbits** decays like $\ln t / t$ (linear growth of $\|u_1\|$), e.g. ≈0.005
at $t=1000$, so the finite-time mLCE alone is a weaker discriminator than SALI.

### 2.4 Hermite-interpolated section crossings (`_hermite_crossing`)

With a fixed step the section $x=0$ is crossed between steps. For each orbit with
$x_{n-1} < 0 \le x_n$ (which implies $p_x > 0$ at the crossing), the code builds the
cubic Hermite interpolant on $s \in [0,1]$ ($t = t_{n-1} + s\,dt$) from end-point values
and end-point derivatives — the equations of motion give these for free:

- $x(s)$ from $x_{0,1}$ and $dt\,p_{x,0}$, $dt\,p_{x,1}$;
- $y(s)$ from $y_{0,1}$ and $dt\,p_{y,0}$, $dt\,p_{y,1}$;
- $p_y(s)$ from $p_{y,0}, p_{y,1}$ and $dt\,F_{y,0}$, $dt\,F_{y,1}$.

The root of $x(s)=0$ is found by 4 Newton iterations from the linear guess
$s = x_0/(x_0 - x_1)$, then $(y, p_y)$ are evaluated there. A cubic Hermite interpolant has
$O(dt^4)$ error, matching the integrator's order. Check: first crossing agrees with an
independent DOP853 (rtol $10^{-12}$) return map to $10^{-7}$ at $dt=0.01$
(`test_phase1.py`).

### 2.5 Escape guard

Every renormalisation step, orbits with $r > $ `R_ESCAPE` (= 2, a module global that
`truncation_onset.py` temporarily sets to 4 for bound potentials at high E) or non-finite
coordinates are flagged `escaped`, frozen at the origin with $p=0$ (a fixed point, so they
cannot overflow), and their SALI/mLCE/`t_chaos` are returned as NaN.

### Function

`run(w0, t_end, pot="toda", dt=0.02, tangent=True, record_sos=False, renorm_every=10, seed=0)`
→ dict with `w` (final states), `E0`, `dE` (max $|E - E_0|$, sampled only at renorm
steps), `escaped`, and if `tangent`: `sali`, `sali_min`, `mlce`, `t_chaos`
(inf = never flagged); if `record_sos`: `sos = (orbit_index, t, y, p_y)` flat arrays.

### Pitfalls

- $t_\text{end}$ is rounded up to a multiple of $dt$; mLCE divides by the time up to the last
  renormalisation.
- Hessians are looked up by potential name in `HESSIANS`; a potential registered only in
  `POTENTIALS` (not via `family.register`) fails with `tangent=True`.
- `dE` is sampled every 10 steps, so it can miss the true maximum slightly.

---

## 3. `grid.py` — chaos maps of the section

**Used by:** `phase1_demo` (`chaos_map`), `make_data`, `compare_integrals`,
`harmonic_channels`, `toda_to_hh`, `truncation_onset` (`chaos_map_cached`), `sea.py`;
`periodic.scan_periodic` uses `section_bounds`.

**What it does.** At fixed $E$, every point $(y, p_y)$ of the section with
$\tfrac12 p_y^2 + \Phi(0,y) < E$ defines a unique orbit ($x=0$, $p_x = +\sqrt{2(E-\Phi(0,y)) - p_y^2}$).
A uniform $n\times n$ grid over the allowed region is launched through `fastint.run`
(chunks of 4000 orbits) and classified chaotic iff `sali_min` $< 10^{-8}$.

**Why area fractions are meaningful.** The section map is area-preserving in $(y, p_y)$
(these are canonical coordinates on the section), so the natural invariant measure on
the section is Lebesgue area. A uniform grid in $(y,p_y)$ therefore samples area
uniformly, and "regular fraction" = fraction of grid points not flagged chaotic =
fraction of section *area* occupied by regular orbits (to grid resolution and $T$).

### Functions

- `section_bounds(E, pot)` → $(y_\min, y_\max, p_{y,\max})$ of the connected allowed interval
  of $y$ containing 0 on $x=0$ (HH has a second, unbound interval beyond the saddle at
  $y=1$). Scans $y\in[-1.5, 1.5]$ with 30001 points.
- `section_grid(E, pot="hh", n=100, pad=0.01)` → `Y, PY, mask, w0`.
- `chaos_map(E, pot="hh", n=100, t_end=1000, dt=0.02, chunk=4000)` → dict with grids
  (NaN outside allowed region) `log_sali` ($\log_{10}$ `sali_min`, floored at $-16$), `mlce`,
  `chaotic` (0/1), `t_chaos`, and scalars `regular_fraction`, `max_dE`, `t_end`.
- `chaos_map_cached(E, pot, n=120, t_end=3000, ...)` caches to
  `results/chaosmap_<pot>_E<E:.5f>_n<n>_T<T>.npz`.

### Numerical choices and accuracy

Production maps: $n = 100$–$120$, $T = 3000$, $dt = 0.02$. Fractions quoted in PLAN, e.g.
regular fraction at $T=3000$: 0.99 (E=0.084), 0.90 (0.10), 0.45 (0.124), 0.26 (0.14), 0.04 (0.165).

### Pitfalls

- **Escaped orbits are counted as regular.** For escapers `sali_min` is NaN and
  `NaN < 1e-8` is False, so `regular_fraction` treats them as regular. Harmless for
  current production runs (all are below the respective escape energies — HH maps
  at $E \le 0.165 < 1/6$, `toda5` only to $E=0.35 <$ 0.359, and `harmonic_channels.py`
  skips unbound cases), but it would be wrong above an escape energy.
- **Cache key** contains only `pot, E, n, t_end`: changing `dt`, the SALI threshold,
  the RNG seed or `fastint.R_ESCAPE` does *not* invalidate an existing cache file.
- `section_bounds` scans $|y| \le 1.5$ only; enough for Toda up to $E \approx 1.5$ and the
  family potentials used, but would silently truncate a wider section.
- The grid covers $|p_y| \le p_{y,\max}$ over the whole $y$ range, so many grid points are
  outside the allowed oval; they are masked, and the fraction is over allowed points only.

---

## 4. `periodic.py` — periodic orbits, monodromy, Greene's residue, continuation

**Used by:** `phase1_demo` (`scan_periodic`, `orbit_points`), `periodic_families`
(`scan_periodic`, `continue_family`), `islands_compare` (`find_periodic`, `jacobian`).

### Physics

Let $P:(y,p_y)\mapsto(y',p_y')$ be the return map to $x=0$, $p_x>0$ at fixed $E$. A periodic
orbit crossing the section $n$ times per period is a fixed point $P^n(z^*) = z^*$.

**Newton.** Solve $F(z) = P^n(z) - z = 0$: $DF = M - \mathbb 1$ with
$M = DP^n(z)$, the $2\times2$ *monodromy matrix* (linearised return map). Step
$\delta z = -(M - \mathbb 1)^{-1}F$, damped to length $\le 0.05$; converged when
$|F| < 10^{-10}$ (max 30 iterations).

**Stability, Greene's residue.** $P$ is area-preserving, so $\det M = 1$ and the
eigenvalues are $\lambda, 1/\lambda$ with $\operatorname{tr}M = \lambda + 1/\lambda$. Define
$R = (2 - \operatorname{tr}M)/4$:

- $0 < R < 1$ ⇔ $|\operatorname{tr}M| < 2$ ⇔ $\lambda = e^{\pm 2\pi i\nu}$: elliptic, **stable**,
  an island centre. Then $\operatorname{tr}M = 2\cos 2\pi\nu$ and $R = \sin^2(\pi\nu)$, where
  $\nu$ is the rotation number of nearby orbits around the fixed point (per $n$ returns).
  Example (PLAN): HH loop orbit at $E=1/12$, $R = 0.338 \Rightarrow \nu \approx 0.20$.
- $R < 0$: hyperbolic (real $\lambda > 1$), an X-point. $R > 1$: reflection-hyperbolic
  ($\lambda < -1$). $R$ crossing 1 is a period-doubling bifurcation; $R$ crossing 0 is a
  tangent/pitchfork-type bifurcation.
- $R = 0$ ($\operatorname{tr} M = 2$, $M$ a shear): **parabolic**. This is what fixed points
  on a *resonant torus of an integrable system* look like (Toda at $E=1/12$ has a
  continuum of $R\approx0$ fixed points). `PARABOLIC_TOL = 1e-4`.

### How $M$ is computed — differs from the plan

The module computes $M$ by **central finite differences** of $P^n$ (`jacobian`, step
$h = 10^{-6}$), not by integrating the variational equations as PLAN Phase 1 item 1 says.
Justification in the docstring: the DOP853 return map (rtol $10^{-12}$, atol $10^{-13}$) is accurate
to $\sim10^{-11}$–$10^{-12}$, so the difference quotient has error $\sim 10^{-12}/10^{-6} + h^2 \sim 10^{-6}$–$10^{-5}$,
ample for Newton and for $R$ to ~4–5 digits. Each Newton iteration costs 5 return-map
integrations.

### Functions

| Function | Does |
|---|---|
| `return_map(z, E, pot="hh", n=1, rtol=1e-12, atol=1e-13, t_max=None)` | $P^n(z)$ and total time; DOP853 with a direction-+1 event on $x$; ignores events at $t < 10^{-6}$ (the start point itself); `ValueError` if $z$ forbidden, `RuntimeError` if no return within $t_\max = 50$ per crossing |
| `jacobian(z, E, pot, n, h=1e-6)` | $M = DP^n$ by central differences |
| `find_periodic(z0, E, pot, n=1, tol=1e-10, maxit=30)` | `PeriodicOrbit` or `None` |
| `PeriodicOrbit` | fields `z, E, n, T, residue, M, pot`; `.kind` ∈ {parabolic, stable, unstable}, `.stable` |
| `orbit_points(po, n_out=2000)` | one period in real space, shape `(4, n_out)` |
| `dedupe(orbits, tol=1e-6)` | removes duplicates, comparing against all $n$ section points of each orbit |
| `continue_family(po, energies)` | natural-parameter continuation in $E$, linear extrapolation of $z$ from the last two points; stops at the first Newton failure or a jump $>0.1$ |
| `scan_periodic(E, pot, n=1, grid=25, threshold=0.05, max_seeds=60)` | seeds = grid points with $|P^n z - z| < 0.05$, refined and deduplicated |

### Pitfalls

- An orbit lying *in* the section plane (e.g. the member of the stable triple along the
  $y$-axis, $x\equiv0$) is never seen.
- `scan_periodic` misses orbits at higher $E$ (PLAN); use `continue_family`.
- Continuation stops at folds and bifurcations (it does not switch branches), and the
  0.1 jump test is a heuristic.
- `kind` for $|R|<10^{-4}$ is "parabolic" even in HH; near a bifurcation of a real HH orbit
  that label means "marginal", not "integrable".

---

## 5. `freq.py` — NAFF frequency analysis and Laskar's diffusion indicator

**Used by:** `orbits3d`, `toda_actions` (`naff`); tests.

### Method (compact NAFF, Laskar 1990/1993)

A quasi-periodic signal is $f(t) = \sum_k a_k e^{i\omega_k t}$. The FFT locates a line only
to the bin width $2\pi/T$. NAFF refines:

1. multiply by the Hann window $\chi(t) \propto 1 - \cos(2\pi t/T)$ (`p = 1`, normalised to
   unit sum), FFT, take the highest peak $\omega_0$;
2. maximise $|\langle f, e^{i\omega t}\rangle_\chi| = |\sum_t f\,\chi\, e^{-i\omega t}|$ over $\omega \in [\omega_0 - \delta, \omega_0 + \delta]$
   ($\delta$ = one bin) with a bounded scalar optimiser (`xatol` $10^{-13}$ relative);
3. amplitude $a = \langle f, e^{i\omega t}\rangle_\chi / \langle e^{i\omega t}, e^{i\omega t}\rangle_\chi$; subtract $a\,e^{i\omega t}$ and repeat.

The window suppresses leakage from other lines; with a Hann window the frequency error
of an isolated line scales as $T^{-4}$ (Laskar: $T^{-(2p+2)}$) instead of $T^{-1}$.
Measured on test signals: $\sim10^{-8}$ (PLAN, `test_phase1.py`).

**Complex signals.** Use $z = q + ip$, not $q$ alone: for a harmonic oscillator
$q + ip \propto e^{-i\omega t}$, a single line whose sign gives the sense of rotation, rather
than the pair $\pm\omega$ that a real signal produces.

**Simplification vs full NAFF.** Successive lines are subtracted as found, without
Gram–Schmidt orthogonalisation of the basis $\{e^{i\omega_k t}\}$; for well-separated lines
this is fine, for near-degenerate lines the later amplitudes are less accurate.

### Functions

- `naff(f, dt, n_freq=5, p=1)` → `(freqs, amps)` (rad/time).
- `sample_orbit(w0, t_end, pot="hh", dt=0.05)` → DOP853 (rtol $10^{-11}$) orbit on a uniform grid, `(4, n)`.
- `leading_frequencies(w, dt, n_freq=1)` → NAFF of $x+ip_x$ and $y+ip_y$.
- `frequency_diffusion(w0, t_end, pot, dt)` → $\log_{10}|\Delta\nu/\nu|$ of the leading frequency
  of $y + ip_y$ between the two halves of the orbit. Regular: a fixed frequency, so
  $\lesssim -8$ at $T=1000$ (test demands $<-5$); chaotic: $-3$ to $-1$ (test: $>-4$).

### Pitfalls

- "Leading" line = largest amplitude; it can jump between two lines of similar
  amplitude from one half to the other, giving a spurious large diffusion value.

---

## 6. `orbits.py` — accurate single-orbit integration and sections

**Used by:** `sos_compare` (`sos_points`), `orbit_gallery`, `make_data`
(`start_on_x0`, `integrate`), `toda_actions`, tests.

Thin wrapper around `solve_ivp(..., method="DOP853", rtol=1e-11, atol=1e-12)`
(the docstring notes FrontiersPython's rtol $10^{-5}$ is fine for pictures but too loose for
actions/frequencies).

- `start_on_x0(E, y, py, phi, px_sign=+1)` → $(0, y, \pm\sqrt{2(E-\Phi(0,y)) - p_y^2}, p_y)$.
- `integrate(w0, t_end, pot="toda", n_out=None, ..., section=True)` → the `solve_ivp`
  solution; with `section=True`, crossings of $x=0$ with $\dot x>0$ (event direction +1) in `sol.y_events[0]`.
- `sos_points(E, y, py, t_end=2000, pot="toda")` → $(y, p_y)$ of all crossings.

Note: DOP853 is not symplectic; at rtol $10^{-11}$ the energy drift is negligible for
$T\sim10^3$ but this module is not the tool for $T = 10^5$ runs (use `fastint`).

---

## 7. `sea.py` — geometry of the chaotic sea (stickiness, Poisson counts)

**Used by:** `stickiness`, `sticky_attribution`, `poisson_counts`, `export_explorer`, `orbits3d`.

- `load(E, n_map=120, t_map=3000)` → `(orbits, cmap)`: the long-orbit file
  `results/longorbits_hh_E<E>.npz` written by `scripts/make_data.py` (16 chaotic orbits ×
  $T=10^5$, Yoshida $dt=0.02$, ~239k crossings in total over the 7 energies per PLAN) and the
  cached chaos map. The orbit file also stores `component`: the largest 8-connected
  chaotic component of the map (computed in `make_data.main_component`), i.e. "the sea".
- `SeaGeometry(cmap, comp)`: pixel geometry. `obstacle` = allowed pixels not in the sea
  (islands, plus any detached chaotic layers); `islands` = 8-connected labels of the
  obstacles; `dist` = Euclidean distance transform (in pixels) to the nearest obstacle;
  `near` = label of that nearest island. Methods: `pixel(y, py)` → (row, col) by rounding
  (clipped), `island_sizes()` (pixels), `island_centres()` (deepest pixel of each island,
  i.e. maximum distance to the sea, with that depth).
- `block_counts(i, j, shape, b)` / `block_sum(grid, b)`: coarse-grain counts and areas on
  $b\times b$ blocks with identical block layout, for the count-dispersion (Poisson) test
  where the expected count in a block is proportional to its sea area.

**Physics behind it.** If a chaotic orbit fills its component ergodically, its section
points are distributed with uniform density in $(y,p_y)$ over the component (area
preservation), so counts in cells of equal sea area are Poisson after thinning out
correlated successive crossings; departures concentrate near island edges (stickiness).
"Distance to nearest island" is the coordinate used to locate those sticky layers.

**Limitations.** Everything is at pixel resolution of the chaos map (120²); "obstacle"
includes chaotic regions not connected to the main sea at that resolution; at $E=0.105$
the sea is a thin layer and the distance-based core fails (PLAN).

---

## 8. `toda_torus.py` — Toda tori: actions, frequencies, angles, Fourier coefficients of $\Delta$

**Used by:** `toda_actions`, `toda_J_table`, `resonances`, `islands_compare`,
`islands_phase`, `toda_first_order`; tested in `test_phase2.py`. This is the core of Phase 2
and the input to Phase 3.

### 8.1 Idea: the torus is swept out by two commuting flows

$H_T$ and $I$ Poisson-commute, $\{H_T, I\} = 0$ (checked numerically at a point in
`test_involution`). Their Hamiltonian flows $\varphi^H_t$ and $\varphi^I_s$ therefore commute,
and the joint orbit $\{\varphi^H_t\varphi^I_s z_0\}$ of a point is the whole invariant torus
$\{H_T = E, I = I_0\}$ (Arnold–Liouville). The map $(t,s)\mapsto\varphi^H_t\varphi^I_s z_0$ from
$\mathbb R^2$ onto the torus is periodic: the set of $(t,s)$ with
$\varphi^H_t\varphi^I_s z_0 = z_0$ is a 2D lattice $\Lambda$, the **period lattice**, and the
torus is $\mathbb R^2/\Lambda$. Choose a basis $\mathbf v_k = (T_k, S_k)$, $k=1,2$, and
collect it in $V = [\mathbf v_1\ \mathbf v_2]$ (columns).

Vector fields used: $X_H = (p_x, p_y, F_x, F_y)$ and
$X_I = (\partial_{p_x}I, \partial_{p_y}I, -\partial_xI, -\partial_yI)$ (`x_h`, `grad_i`, `x_i`).

### 8.2 Angles

Define angles by $(t, s) = V\boldsymbol\theta/2\pi$: going once round basis cycle $k$
advances $\theta_k$ by $2\pi$. These are the action-angle angles (up to a constant shift
fixed by $\theta(z_0) = 0$). Moving along the $H$ flow for time $t$ advances
$\boldsymbol\theta$ by $2\pi V^{-1}(t,0)^T$, so

$$
\boldsymbol\Omega \equiv \dot{\boldsymbol\theta} = 2\pi V^{-1}\binom10,\qquad
\boldsymbol\Omega^I \equiv \frac{d\boldsymbol\theta}{ds} = 2\pi V^{-1}\binom01,
\qquad\text{i.e.}\quad [\boldsymbol\Omega\ \ \boldsymbol\Omega^I] = 2\pi V^{-1}.
$$

Equivalently $T_k\boldsymbol\Omega + S_k\boldsymbol\Omega^I = 2\pi\mathbf e_k$: a lattice vector
brings every angle back to itself mod $2\pi$.

### 8.3 Actions

$J_k = \frac1{2\pi}\oint_{\gamma_k} \mathbf p\cdot d\mathbf q$ along any loop in the homology
class of cycle $k$ (independent of the loop because $\mathbf p\cdot d\mathbf q$ is closed on a
Lagrangian torus). The code uses the loop: $I$-flow for $s\in[0,S_k]$, then $H$-flow for
$t\in[0,T_k]$ — it closes because $\mathbf v_k\in\Lambda$. Along a Hamiltonian flow of $G$,
$d\mathbf q = \partial_{\mathbf p}G\,d\tau$, so

$$
J_k = \frac1{2\pi}\left[\int_0^{T_k}\mathbf p\cdot\partial_{\mathbf p}H\,dt + \int_0^{S_k}\mathbf p\cdot\partial_{\mathbf p}I\,ds\right]
= \frac1{2\pi}\left[\int 2K\,dt + \int (3I_3 + I_1)\,ds\right],
$$

$K$ the kinetic energy, $I_3$/$I_1$ the cubic/linear-in-$p$ parts of $I$ (Euler's theorem
for homogeneous functions). The integrands are carried as a 5th ODE component
(`_flow`, `flow_hi`).

### 8.4 $\partial J/\partial(E, I) = V^T/2\pi$, exactly

Since $H_T$ and $I$ are functions of $\mathbf J$ alone, $\partial H/\partial\mathbf J = \boldsymbol\Omega$ and
$\partial I/\partial\mathbf J = \boldsymbol\Omega^I$, i.e. the Jacobian
$\partial(H,I)/\partial(J_1,J_2) = [\boldsymbol\Omega\ \boldsymbol\Omega^I]^T = 2\pi V^{-T}$. Inverting,

$$
\frac{\partial(J_1,J_2)}{\partial(E,I)} = \frac{V^T}{2\pi},\qquad
\frac{\partial J_k}{\partial E} = \frac{T_k}{2\pi},\quad \frac{\partial J_k}{\partial I} = \frac{S_k}{2\pi}.
$$

(The first is the familiar "$\partial J/\partial E = $ period$/2\pi$" generalised to the lattice.)
No splines, sections or numerical derivatives are needed: the frequencies come from
inverting the lattice matrix. This replaces the note's spline fit of $J(H_T, I)$.

**The note's check formula is wrong as stated.** toda.pdf proposes
$\Omega_i = 2\delta E/(J_{i+} - J_{i-})$ from neighbouring tori at $E\pm\delta E$. At fixed $I$
both actions change with $E$, so this is $1/(\partial J_i/\partial E)_I = 2\pi/T_i$, not
$\Omega_i = (\partial H/\partial J_i)_{J_j}$. At $E = 1/12$ it gives (1.04, 2.54) where the true
$\boldsymbol\Omega = (1.008, 0.088)$ (PLAN). The test therefore compares the full Jacobian.

### 8.5 The angle grid and the Fourier coefficients $h_{\mathbf k}$

The note's angle ODE $d\mathbf w/d\theta_k = [\mathbf w, J_k]$ becomes, by the chain rule,
$[\mathbf w, J_k] = \frac{\partial J_k}{\partial E}[\mathbf w, H] + \frac{\partial J_k}{\partial I}[\mathbf w, I]
= (T_k X_H + S_k X_I)/2\pi$: a combined flow (`angle_field`). `grid(n)` integrates
$\theta_1$ from $z_0$ at $n$ equally spaced angles, then $\theta_2$ from each of those points
(all $n$ at once as one ODE of size $4n$), giving $z(\theta_1,\theta_2)$ on an $n\times n$ grid.
`fourier(fn=Δ, n)` evaluates $\Delta$ there and returns
$c_{\mathbf k} = n^{-2}\,\text{FFT2}[\Delta]$, so that $\Delta = \sum_{\mathbf k} c_{\mathbf k} e^{i\mathbf k\cdot\boldsymbol\theta}$;
these are the note's $h_{\mathbf k}(\mathbf J)$, with $\mathbf k$ in numpy FFT order ($k = 0..n/2-1, -n/2..-1$).
Because $\Delta$ is smooth and analytic on the torus the coefficients decay exponentially:
converged to 10 digits at $32\times32$ (PLAN). $h_{\mathbf 0}$ equals the time-average of $\Delta$
along an orbit on the torus to $10^{-7}$ (PLAN).

### 8.6 Finding the lattice (numerics)

1. **Near-returns** (`_near_returns`): integrate $X_H$ for $t_\max = 80$ and $X_I$ for
   $s_\max$ (scaled by the ratio of the two flows' speeds, capped at $5t_\max$) with dense
   output, sample every 0.02, take the 8 deepest local minima of $|z(\tau) - z_0|$.
2. **Gauss–Newton** (`_refine`): solve $\varphi^H_t\varphi^I_s z_0 = z_0$ for $(t,s)$; the
   $4\times2$ Jacobian is $[X_H(z)\ X_I(z)]$, solved by least squares. Because the flows
   commute, each correction is applied to the current end point rather than
   re-integrating from $z_0$. Accept if the residual $<10^{-9}$.
3. **Basis from many exact periods** (`lattice_from_generators`): long returns are
   combinations of the basis with large coefficients (~500 cells). Take the direction
   $\hat d$ of the shortest vector; run Euclid's algorithm on components across $\hat d$
   to get the lattice's generator with smallest nonzero cross-component; the remainders
   lie along $\hat d$ and Euclid on their along-components gives the short vector. Finish
   with Lagrange–Gauss reduction (`_reduce`) in the metric `diag(1, (|X_I|/|X_H|)^2)`
   (puts $t$ and $s$ on comparable scales). Tolerance `eps = 1e-4` (real lattice spacings
   $\gtrsim0.05$, noise $<10^{-6}$).
4. **Near-resonant tori**: when $\Omega_\text{slow}\approx0$ nearly all near-returns are
   multiples of one periodic orbit and may span only a sublattice. The rational points
   $V(a,b)^T/n$, $n\in\{2,3,5\}$, are refined; one that closes and is *not* an integer
   combination of the current basis is added (up to 4 rounds).
5. **Polish** each basis vector with Gauss–Newton; raise if it does not close or moved by
   $>10^{-4}$ relative; `_check_size` rejects implausibly long bases.
6. **Fallback** (`period_lattice_window`): scan short *combined* returns, $\sigma\in[-1.5,1.5]$
   on the $I$-flow then $t\le14$ on the $H$-flow, keeping close approaches ($<0.05$).
   Used if the main search fails or the cell area $|\det V|$ jumps by $>3\%$ relative to the
   neighbouring torus `ref` (cell area varies smoothly between neighbours; a jump means a
   sub- or super-lattice). Regression test: `test_lattice_complete_on_line_orbit_torus`.

### 8.7 Choice of basis: canonical fast/slow, and continuation

The lattice determines the torus but not the basis: any $V' = VM$, $M\in GL(2,\mathbb Z)$,
is equally valid, with $\boldsymbol\Omega' = M^{-1}\boldsymbol\Omega$ and harmonics relabelled. Two
rules fix it:

- `canonical_basis(V)`: Euclid on the frequency pair (tracking the integer matrix $N$
  with $\boldsymbol\Omega' = N\boldsymbol\Omega$) until the smaller is $<\tfrac12$ the larger and the larger is
  $<1.5$; order fast first; make both positive; return $V N^{-1}$. Result: $\Omega_\text{fast}\approx1$
  (the harmonic-oscillator limit; PLAN quotes 1.00–1.02, and the near-$I=0$ test torus at $E=1/12$ has 1.055) and $\Omega_\text{slow}$ the small
  precession frequency.
- `match_basis(V, V_ref)`: on a neighbouring torus, $M = \text{round}(V^{-1}V_\text{ref})$; if not
  unimodular, the closest $VU$ over all unimodular $U$ with entries in $[-3,3]$. This
  keeps labels $\mathbf k$ continuous along a family (continuation in $I$ or $E$), which a
  per-torus canonical choice need not do (e.g. where $\Omega_\text{slow}$ changes sign at $I = 0$).

### 8.8 `TodaTorus` and helpers

`TodaTorus(z0, ref=None)`: computes `E`, `I`, the lattice `V` (columns $(T_k,S_k)$),
`Omega`, `OmegaI`, `dJdEI` (= $V^T/2\pi$, rows $k$) and `J`. Methods: `set_basis(V)`,
`angle_field(k)`, `point(theta)` (phase-space point at angles $\theta$), `angles_of(z, guess)`
(Newton on $(t,s)$, then $\theta = 2\pi V^{-1}(t,s)$ mod $2\pi$), `grid(n=64)` → shape `(4, n, n)`,
`fourier(fn=None, n=64)` → `(c, k1, k2)`.

Constructors: `section_point(E, y, py)`, `torus_on_section(E, y, py, ref=None)`,
`section_point_EI(E, I, y, py_guess)` (finds $p_y$ on $x=0$ with given $I$ by sign-change
bracketing on 801 points and `brentq`, choosing the root nearest `py_guess`).

### 8.9 Accuracy (from tests and PLAN)

Lattice closes to $<10^{-9}$; $\partial J/\partial(E,I)$ vs finite differences: 7–9 digits; NAFF lines of
$x+ip_x$ at integer combinations of $\boldsymbol\Omega$ to $10^{-7}$–$10^{-10}$; angles along an orbit linear in $t$
with slope $\boldsymbol\Omega$ to $10^{-10}$. DOP853 tolerances rtol $10^{-12}$, atol $10^{-13}$ throughout.

### 8.10 Pitfalls

- **Phases of $h_{\mathbf k}$ depend on the angle origin $z_0$** ($h_{\mathbf k}\to h_{\mathbf k}e^{i\mathbf k\cdot\boldsymbol\theta_0}$)
  and the labels $\mathbf k$ on the basis ($\mathbf k' = M^T\mathbf k$). Only $|h_{\mathbf k}|$ is basis-
  and origin-independent; compare phases only within one consistently constructed set.
- On the exactly resonant torus $I=0$ ($\Omega_\text{slow}=0$) the lattice search is at its
  most fragile; `lattice_from_generators` raises if all vectors are parallel.
- A single torus costs many long DOP853 integrations (seconds each), so grids of tori are
  built by scripts and cached in `results/`.
- `canonical_basis` stops at the first reduced pair satisfying its two inequalities; it
  does not literally search for the $\Omega_\text{fast}$ closest to 1 as the docstring says.
  In practice it gives $\Omega_\text{fast}\approx1.00$–$1.06$.

---

## 9. `gustavson.py` — Birkhoff–Gustavson normal form (the oscillator baseline)

**Used by:** `compare_integrals` (`gustavson_integral`, `PolyEval`), `stability_compare`
(`normal_form`, `hh_hamiltonian`, `gustavson_integral`, `PolyEval`, `lie_exp`; the
normal-form-coordinate map and the flow of $K_N$ live in that script's `NormalForm` class).

### 9.1 Coordinates

Per degree of freedom, $z_j = (q_j - ip_j)/\sqrt2$, $w_j = (q_j + ip_j)/\sqrt2$, so
$q_j = (z_j + w_j)/\sqrt2$, $p_j = i(z_j - w_j)/\sqrt2$, $\{z_j, w_j\} = i$, and

$$
\{f, g\} = i\sum_j\left(\frac{\partial f}{\partial z_j}\frac{\partial g}{\partial w_j} - \frac{\partial f}{\partial w_j}\frac{\partial g}{\partial z_j}\right),
\qquad H_2 = \tfrac12\sum_j(q_j^2+p_j^2) = z_1w_1 + z_2w_2.
$$

For a monomial $m = z^{\mathbf a}w^{\mathbf b}$, $\{H_2, m\} = i(|\mathbf b| - |\mathbf a|)\,m$
($|\mathbf a| = a_1 + a_2$): monomials are eigenvectors of $\{H_2,\cdot\}$. Since both
frequencies equal 1 (the 1:1 resonance), the kernel is all monomials with
$|\mathbf a| = |\mathbf b|$, including mixed ones like $z_1^2w_2^2$ — not just functions of
$z_1w_1, z_2w_2$. These are the **1:1-resonant terms** that cannot be removed and are kept.
They exist only at even degree.

Polynomials are dicts `{(a1, a2, b1, b2): coeff}`; `bracket(f, g, nmax)` truncates at total degree `nmax`.

### 9.2 Lie-series normalisation

$L_W f \equiv \{f, W\}$, $\exp(L_W)f = f + \{f,W\} + \tfrac12\{\{f,W\},W\} + \dots$ (`lie_exp`,
stops when terms exceed degree `nmax`). $\exp(L_W)$ is the pull-back by the time-1 flow
of $W$: a canonical transformation, and an automorphism of products and brackets.

At degree $n = 3, \dots, N$ (`normal_form(H, N)`): the degree-$n$ part of $\exp(L_{W_n})K$ is
$K_n + \{H_2, W_n\}$ (higher brackets raise the degree since $\deg W_n \ge 3$). The
**homological equation** $\{H_2, W_n\} = -(\text{non-resonant part of } K_n)$ is solved
monomial by monomial:
$W_n[m] = -c_m/(i k_m)$, $k_m = |\mathbf b| - |\mathbf a| \ne 0$. Then $K \leftarrow \exp(L_{W_n})K$,
truncated at degree $N$. At odd $n$ every monomial is non-resonant, so the normal form
$K_N = H_2 + K_4 + K_6 + \dots$ has only even-degree resonant terms and satisfies
$\{K_N, H_2\} = 0$ to degree $N$.

### 9.3 Gustavson's integral and normal-form coordinates

With $\mathcal T = \exp(L_{W_N})\cdots\exp(L_{W_3})$ (applied $W_3$ first), $K = \mathcal T H$. Since
$\mathcal T$ preserves brackets, $\{K, H_2\} = 0 \Rightarrow \{H, \mathcal T^{-1}H_2\} = 0$. So

$$
G_N = \exp(-L_{W_3})\cdots\exp(-L_{W_N})\,H_2 \quad(\text{apply } W_N \text{ first, } W_3 \text{ last}),
$$

truncated at degree $N$, is an approximate integral of HH (`gustavson_integral(N)`; the
code loops `for W in reversed(Ws)` with sign $-1$, matching this order). Equivalently,
normal-form coordinates $\zeta_j = \mathcal T^{-1}z_j$ satisfy $H(z) = K(\zeta(z))$ and
$G = H_2(\zeta(z))$; `stability_compare.py` builds exactly these (truncated at degree $N-1$)
to map HH points into normal-form coordinates and flow $K_N$ there.

$G_N$ conserved to $O(r^{N+1})$; the series is asymptotic, not convergent (PLAN: $N=10$ is worse than
$N=8$ for some quantities above $E\approx0.12$). PLAN's "order" $N$ = highest degree kept;
$N=4$ is degenerate for the triple-orbit structure ($R\equiv0$).

### 9.4 Other functions

`poly_from_qp(coeffs)` converts a polynomial in $(q_1,q_2,p_1,p_2)$; `hh_hamiltonian()` is HH in
$(z,w)$; `H2`; `truncate`, `add`, `degree`; `PolyEval(p)` vectorised evaluation at real
points `(..., 4)`, returning the real part (the polynomials represent real functions; the
imaginary part is round-off).

### Pitfalls

- Coefficients below $10^{-15}$ (absolute) are dropped in `add`/`bracket`.
- `_lin` in this module is dead code (unused).
- Cost grows quickly with $N$ (pure-Python dict algebra); $N\le10$ is what is used.

---

## 10. `family.py` — potentials between Toda and HH

**Used by:** `toda_to_hh`, `truncation_onset`, `harmonic_channels`; tested in `test_family.py`.

Writes $\Phi_T = \sum_j e^{u_j}/24 - 1/8$ and defines interpolating families. `register(name)`
builds `(phi, force, hess)` and inserts them into `POTENTIALS` and `fastint.HESSIANS`, so
every tool works with the new name.

| Name | Potential | Notes |
|---|---|---|
| `toda<N>` (`truncated(N)`) | $\sum_j S_N(u_j)/24 - 1/8$, $S_N$ = Taylor polynomial of $e^u$ to order $N$ | $N=3$ is exactly HH, $N\to\infty$ Toda. Force uses $S_{N-1}$, Hessian $S_{N-2}$ (since $S_N' = S_{N-1}$). Even $N$: $S_N(u) > 0$ for all $u$ and grows as $u^N$, bound at all $E$; odd $N$: $S_N$ has a real zero, escape saddle (N=3: 1/6, N=5: 0.359). $\Delta_N = O(r^{N+1})$. |
| `mix<λ>` (`mixed(λ)`) | $(1-\lambda)\Phi_T + \lambda\Phi_{HH} = \Phi_T + \lambda\Delta$ | $\lambda$ = perturbation strength of the Toda→HH theory; $h_{\mathbf k}\propto\lambda$, natural for resonance-overlap scaling. |
| `ord<s>` (`fractional(s)`) | $(1-f)\Phi_N + f\Phi_{N+1} = \Phi_N + fP_{N+1}$, $N = \lfloor s\rfloor$, $f = s - N$ | continuous Taylor order; $s\in[3,4]$ slides in Toda's quartic term $P_4$. |
| `harm<l0>_<l3>_<l6>` | see `harmonics.py` | |

`escape_energy(name, y_max=3)` → the first local maximum of $\Phi(0, y)$ on $y>0$ (refined
by bounded minimisation), or `inf`. Uses the $+y$ axis because for the $C_3$-symmetric
potentials one of the three saddles lies there (HH: $(0,1)$, $E = 1/6$).

### Pitfalls

- `escape_energy` only searches the $+y$ axis. Correct for every potential with the $C_{3v}$
  symmetry (all of these), but not a general saddle finder.
- The module docstring mentions "two paths" and `register` documents `toda<N>`/`mix<λ>`;
  the code also accepts `ord` and `harm`.
- Name strings are rounded (`mix{λ:.3f}`, `ord{s:.2f}`), so nearby parameters collide in
  the registry and in chaos-map cache files.

---

## 11. `harmonics.py` — angular-harmonic split of $\Delta$

**Used by:** `harmonic_channels` (and `family.register("harm...")`); tested in `test_harmonics.py`.

### 11.1 Jacobi–Anger

Each Toda exponent is $u_j = 4r\cos(\theta - \alpha_j)$ with $\alpha_j = 30°, 150°, -90°$.
Jacobi–Anger: $e^{z\cos\phi} = I_0(z) + 2\sum_{m\ge1}I_m(z)\cos m\phi$ ($I_m$ modified Bessel
functions). Summing over the three directions, $\sum_j\cos m(\theta - \alpha_j)$ vanishes
unless $3\mid m$, when it equals $3\cos m(\theta + \pi/2)$. Hence

$$
\Phi_T = \frac{I_0(4r) - 1}{8} + \frac14\sum_{m\ge1} I_{3m}(4r)\cos\!\big(3m(\theta + \tfrac\pi2)\big)
= T_0(r) + T_3(r)\sin3\theta + [\text{$m=6$: } -\tfrac14 I_6\cos6\theta,\ m = 9, \dots]
$$

while $\Phi_{HH} = r^2/2 + \tfrac13 r^3\sin3\theta$ has only $m=0$ and $m=3$ terms. Channels:

- $D_0 = r^2/2 - T_0(r) = -r^4/2 - 2r^6/9 - \dots$ (central);
- $D_3 = (r^3/3 - T_3(r))\sin3\theta = -\tfrac13 r^5\sin3\theta - \dots$;
- $D_\text{rest} = -(\text{the } m\ge6 \text{ part of Toda}) = +r^6\cos6\theta/45 + \dots$.

$\Delta = D_0 + D_3 + D_\text{rest}$. The family
$\Phi = \Phi_T + l_0D_0 + l_3D_3 + l_6D_\text{rest}$ turns each channel on separately:
$(0,0,0)$ = Toda, $(1,1,1)$ = HH. It answers "which angular part of $\Delta$ makes the chaos".

### 11.2 Series in $s = r^2$

With $I_m(z) = \sum_k (z/2)^{2k+m}/(k!(k+m)!)$:

$$
T_0 = \sum_{k\ge1}\frac{4^k s^k}{8\,(k!)^2},\qquad
T_3\sin3\theta = B(s)\,P_3,\quad B(s) = \sum_{k\ge0}\frac{2^{2k+1}s^k}{k!\,(k+3)!},\quad P_3 = 3x^2y - y^3 = r^3\sin3\theta.
$$

($B(0) = 1/3$ reproduces HH's cubic, $P_3/3 = x^2y - y^3/3$.) Writing them as polynomials in
$s$ times the polynomial $P_3$ avoids $\theta$ and the singularity of polar coordinates at $r=0$,
and makes gradients/Hessians simple: for $g(s)$, $\partial_x g = 2xg'$,
$\partial_{xx}g = 2g' + 4x^2g''$, etc. (`_radial`, `_times_p3`, Horner with derivatives in
`_series`/`_horner`). $D_\text{rest}$ is obtained as $\Phi_T - T_0 - T_3\sin3\theta$ using the
closed-form Toda potential.

### 11.3 Functions

- `toda_parts(x, y)`, `channels(x, y)`: (value, grad, Hessian) of each part, 30-term series.
- `harmonic(l0, l3, l6)` → `(phi, force, hess)` of
  $(1-l_6)\Phi_T + (l_6 - l_0)T_0 + (l_6 - l_3)T_3\sin3\theta + l_0r^2/2 + l_3P_3/3$, with an
  18-term series (docstring: exact to $\sim10^{-15}$ for $r<1.2$; the 18th term at $r=1.2$ is
  $\sim10^{-17}$).
- `name_harm(l0, l3, l6)` → `"harm{l0:.3f}_{l3:.3f}_{l6:.3f}"`.

### Pitfalls

- The series are entire but evaluated with fixed truncation; for $r \gtrsim 2$ (not reached
  in bound runs at the energies used) more terms would be needed.
- Some mixtures are unbound (an escape saddle below $E$); `harmonic_channels.py` checks
  `escape_energy` and skips them.

---

## 12. `plotstyle.py` — shared figure conventions

**Used by:** `harmonic_channels` only (at present). Constants: energy colormap `viridis`
over $E\in[0.02, 1/6]$ (using the 0.08–0.92 part of the map), SALI colormap `magma` on
$\log_{10}$SALI $\in[-12, 0]$, chaos threshold line at $-8$ (= `fastint.SALI_CHAOS`; duplicated
as a constant, not imported). Functions `use()`, `energy_color(E)`, `energy_colorbar`,
`sali_image(ax, cm)`, `sali_colorbar`. Cosmetic mismatch: the docstring's `SECTION_Y` text
differs slightly from the constant.

---

## 13. The test suite `tests/`

Run with `.venv/Scripts/python -m pytest tests` (25 tests; all pass, ~3 min, most of it in
`test_phase2.py`).

### `test_potentials.py`

| Test | Checks | Why it matters |
|---|---|---|
| `test_force_is_minus_grad` (Toda, HH) | analytic forces = $-\nabla\Phi$ by central differences, 20 random points, $10^{-8}$ | a sign or factor error in a force silently gives a different dynamical system |
| `test_toda_reduces_to_hh_at_cubic_order` | $\Delta(r)/\Delta(r/2) = 16$ at $r=0.01$ in 7 directions | $\Delta = O(r^4)$: the cubic expansion of Toda is exactly HH, the premise of treating HH as perturbed Toda |
| `test_energy_and_henon_integral_conserved` | Toda orbit, $T=200$, DOP853: $E$ spread $<10^{-9}$, $I$ spread $<10^{-8}$ (relative) | validates the transcription of Hénon's integral in these reduced coordinates (a wrong coefficient would not be conserved) and the integrator accuracy |

### `test_phase1.py`

| Test | Checks | Why |
|---|---|---|
| `test_naff_recovers_frequencies_beyond_fft_resolution` | two-line complex signal, $T=200$ (FFT bin 0.031): frequencies to $10^{-8}$, $10^{-7}$, amplitude to $10^{-5}$; negative frequency recovered with its sign | NAFF must beat the FFT by many orders; sign = sense of rotation |
| `test_fastint_conserves_energy_and_matches_scipy_section` | Yoshida $dt=0.01$: $|\Delta E| < 10^{-9}$ over $T=200$; first Hermite crossing = DOP853 return map to $10^{-7}$ | symplectic integrator works, and the section points of the fast integrator agree with the accurate one |
| `test_toda_is_regular_and_hh_has_known_chaotic_orbit` | Toda orbit: `sali_min` $>10^{-4}$; HH orbit deep in the $E=1/8$ sea: $<10^{-8}$; mLCE ratio $>5$ and chaotic mLCE $>0.03$ | Toda is integrable, so *no* Toda orbit may be flagged chaotic: a false-positive check of the SALI machinery; plus a true positive |
| `test_hh_loop_orbit_is_stable_periodic` | Newton from $(0.25,0)$ at $E=1/12$ finds the loop orbit, stable, $R = 0.3383\pm0.002$ | Newton + monodromy + residue reproduce a known value |
| `test_frequency_diffusion_separates_regular_from_chaotic` | $\log_{10}|\Delta\nu/\nu| < -5$ regular, $> -4$ chaotic | independent (frequency-based) chaos indicator agrees with SALI |
| `test_continuation_follows_loop_family` | continuation to $E=0.09, 0.10$, stays stable, $R$ increases | continuation works; the trend matches `figures/01_hh_phase_space/periodic_families_hh.png` |

### `test_phase2.py` (the note's checks)

| Test | Checks | Why |
|---|---|---|
| `test_involution` | `grad_i` = finite differences of $I$ ($10^{-8}$); $\{H_T, I\} = 0$ at a point ($10^{-14}$) | the whole torus construction rests on the flows commuting; also validates the hand-derived $\nabla I$ |
| `test_lattice_closes` | each basis vector returns $z_0$ to $10^{-9}$ | basis vectors really are periods |
| `test_check1_finite_differences` | $V^T/2\pi$ vs finite differences of $J$ between tori at $(E\pm10^{-4}, I)$, $(E, I\pm10^{-4})$ (rtol $10^{-5}$); first row of the inverted FD Jacobian = `Omega` (see note below) | the exact Jacobian formula and the action integrals agree; independent of the lattice-derived frequencies |
| `test_check1_naff_lines_are_integer_combinations` | 4 strongest NAFF lines of $x+ip_x$ ($T=1000$) are $k_1\Omega_1 + k_2\Omega_2$, $|k_i|\le4$, to $10^{-6}$ | note's check 1: frequencies from the lattice are the true orbital frequencies |
| `test_check2_angles_are_straight_lines` | angles of points along an orbit (recovered by Newton) are linear in $t$ with slope $\boldsymbol\Omega$, rtol $10^{-8}$ | note's check 2: the angle coordinates are action-angle angles |
| `test_lattice_complete_on_line_orbit_torus` | three tori near the HH stable triple orbit have cell area 1.2761 (not the index-2 value 2.55) | regression for a sublattice bug that mislabelled the resonant harmonic |
| `test_lattice_complete_near_resonance` | near $I=0$ the cell area equals that of a generic neighbour; $\Omega_\text{slow}<0.005$, $\Omega_\text{fast} = 1.055\pm0.01$ | the rational-point search recovers the full lattice when near-returns are all multiples of one periodic orbit |

Note on `test_check1_finite_differences`: its second assertion compares
`inv(fd)[0]` with `Omega`. `inv(fd)` $=\partial(E,I)/\partial\mathbf J$, whose first row is
$\partial E/\partial\mathbf J = \boldsymbol\Omega$, so this is correct (row, not column).

### `test_family.py`

| Test | Checks | Why |
|---|---|---|
| `test_truncation_endpoints` | `toda3` = HH (value and force, $10^{-14}$); `toda30` = Toda ($10^{-13}$) | the family really interpolates between the two |
| `test_force_and_hessian` (`toda5`, `toda6`, `mix0.300`) | forces = $-\nabla\Phi$, Hessians = $-\nabla F$ by FD | Hessians feed the tangent map: a wrong Hessian gives wrong SALI/mLCE while orbits look fine |
| `test_escape_energies` | `toda3`: $1/6$; `toda4`: ∞; `toda5`: $>1/6$; `mix0.500`: ∞ | odd/even truncation boundedness as claimed |

### `test_harmonics.py`

| Test | Checks | Why |
|---|---|---|
| `test_endpoints` | `harm(0,0,0)` = Toda, `harm(1,1,1)` = HH, $10^{-12}$ | the channel decomposition sums to $\Delta$ |
| `test_channel_harmonics` | on a circle $r=0.55$: $D_0$ constant; $D_3$ pure $\sin3\theta$; $D_\text{rest}$ has no $m=0$ or $\sin3\theta$ part but a nonzero $\cos6\theta$ part; $D_0 \approx -r^4/2 - 2r^6/9$ (2%) | the channels are what their names say (Jacobi–Anger done right) |
| `test_force_hessian_fd` | force and Hessian of `harm(0.3, 0.7, 0.5)` vs FD | series derivatives correct |

### What the tests do not cover

`gustavson.py` (no test of $\{H, G_N\} = O(r^{N+1})$ — its correctness is only checked indirectly
by the integral-conservation results in `compare_integrals.py`), `grid.py`, `sea.py`,
`plotstyle.py`, `TodaTorus.fourier` (the $h_{\mathbf 0}$ = time-average check is in PLAN but not a
test), and the hard-coded HH/Toda Hessians in `fastint.py`.
