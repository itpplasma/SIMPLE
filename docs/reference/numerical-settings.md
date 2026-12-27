# Numerical settings

These `&config` keys set step size, event location, failure handling and
random streams. Change them only for resolution studies or diagnostics; the
defaults in `examples/simple_full.in` suit loss-fraction runs. Change one
setting at a time and compare loss statistics, not single trajectories.

## Step size

| Key | Default | Meaning |
|---|---|---|
| `npoiper2` | 0 | microsteps per path length $2\pi R_0$: step $\Delta\tau \le 2\pi R_0/N$ (cm) with $N$ = `npoiper2`, reduced so that the trace holds a whole number of steps. The output times do not change it. 0 chooses $N$ from the field and `step_error` |
| `step_error` | 0 | accepted relative error of bounce frequency and energy for `npoiper2 = 0`. 0 stands for $1/(4\sqrt{n})$ with $n$ = `ntestpart` |
| `check_losses` | `.true.` | trace some markers again with $2N$ steps, without the radial current of the equilibrium file, and from Boozer in canonical flux coordinates, and write the effects on the losses to `loss_error*.dat` |
| `rk_table` | `'rk4'` | coefficients of the explicit steps of `integmode = 23` ([table](#explicit-methods)) |
| `relerr` | 0 | relative tolerance of the Newton solves and of the adaptive methods. 0 stands for `1d-13` in the Newton solves and for the largest tolerance that `step_error` and the trace time allow in the adaptive methods |

### Automatic step

`npoiper2 = 0` takes the fewest steps $N$ per path length $2\pi R_0$ for which both errors below stay under the
accepted error $\varepsilon$ = `step_error`, and prints them. Each error is a mean over the markers in which a wrong
marker counts as 1. If the loss probability of a marker changes by at most $C \ge 1$ times the relative change of its
energy or bounce frequency, the lost fraction changes by at most $C\varepsilon$ for each of the two.

**Bounce frequency.** Near an extremum of $B$ on a field line a guiding centre with the pitch $\lambda$ oscillates or
recedes at a rate of at most

$$\omega = v\sqrt{\frac{1-\lambda^2}{2B}\left|\frac{\partial^2 B}{\partial l^2}\right|}.$$

A midpoint step $h$ turns the phase of the oscillation by $2\arctan(h\omega/2)$ in a well and stretches it by
$2\,\mathrm{artanh}(h\omega/2)$ at a maximum, instead of $h\omega$. The amplitude stays exact, so the error does not
depend on the trace time. The relative error of the rate is at most $(h\omega)^2/9$ for $h\omega \le 1$. SIMPLE takes

$$\left\langle e(h\omega)\right\rangle \le \varepsilon, \qquad
e(x) = \begin{cases} x^2/9 & x \le 1 \\ 1 & x > 1 \end{cases}$$

in the mean over the markers, each at 11 values of the radial coordinate. In Meiss and Albert coordinates
neighbouring field lines approach and separate in $\vartheta$, and $N$ also resolves this in all but the fraction
$\varepsilon$ of the plasma.

**Energy.** A particle sees the field once per step. Harmonics of the field along its orbit that are in resonance with
the steps change its energy at random. The mean square over all pitches grows linearly with time. For a harmonic with
the relative amplitude $a$ that turns by at most $(2n+1)\pi$ per step it is, after $M$ steps,

$$D M \le \left\langle\left(\frac{\Delta E}{E}\right)^2\right\rangle \le D M + 2\pi^2 a^2, \qquad
D = \frac{4\pi a^2}{(2n+1)\pi}\sum_{j=1}^{n} (2\pi j)^2 .$$

SIMPLE predicts the mean of $\min(|\Delta E/E|, 1)$ in the field of the run. A pilot traces $3/\varepsilon$ markers
without collisions for at most 1 % of the steps of the run, but at least ten turns. The squares of the means after
half and all of the pilot are continued linearly to the end of the run. Above $\varepsilon/2$, $N$ grows by 20 % and
the pilot is repeated.

**Check.** At the end of a run without collisions and radial electric field SIMPLE measures both errors for all
markers, the lost ones included. While the mean of one exceeds $\varepsilon$, the markers whose own error exceeds
$\varepsilon$ are traced again with twice as many steps, as long as each repetition halves the mean. If the mean stays
above $\varepsilon$, SIMPLE prints a warning. With a given `npoiper2` it prints the warning at once.

**Effect on the losses.** After the output is written, SIMPLE traces all lost and unresolved markers and a random part $q = 1/5$ of
the confined ones again with $2N$ steps. With $a$ lost markers that are now confined, $b$ sampled confined markers
that are now lost and $n$ markers in total, twice the steps change the lost fraction by

$$\Delta = \frac{b/q - a}{n} \pm \frac{\sqrt{a + b/q^2}}{n}.$$

At least one change counts as sampled, so the error is never below $1/(qn)$. The sample is random, so the mean of
$\Delta$ is the difference between the two steps for any field and trace time, without an assumption on the relation
between energy and losses. Only unresolved markers, which are left out of $n$, shift it. Orbits are chaotic: at 100 ms about 1.5 % of the
markers change their fate at any refinement, as many in one direction as in the other. The step has an effect only if
$\Delta$ exceeds its error.

If $|\Delta|$ exceeds both $\varepsilon$ and twice its error, an automatic run takes $2N$ for all markers, writes the
output again and repeats the comparison. It doubles $N$ at most three times. The markers of the comparison are not traced again. With a
given `npoiper2` SIMPLE prints a warning instead. A difference below twice the error can stay undetected, so the
error of the losses from the steps is known to $|\Delta|$ plus twice its error. If the error of the losses falls as
$N^{-2}$, that of the run with $N$ steps is $4/3$ of the difference to $2N$.

In 144 runs of 2048 alphas for 100 ms in ConStellaration equilibria of $\beta$ up to 5 %, in Boozer and Meiss
coordinates, the lost fraction with the first $N$ differs from that with $8N$ by 0.50 % in the root mean square and by
at most 3.5 %. The comparison doubles the steps in 10 % of them, which leaves 0.34 % and at most 2.0 %. Chance alone
gives 0.25 %, and the statistical error of 2048 alphas is up to 1.1 %.

**Radial current of the equilibrium file.** An equilibrium has no current across its flux surfaces. The field of a
file with too few Fourier modes has one,

$$R = \partial_\theta B_\varphi - \partial_\varphi B_\theta = \mu_0\sqrt g\,J^s \neq 0,
\qquad \delta\dot s = \frac{v_\parallel^2}{\Omega B\sqrt g}\,R,$$

with the gyrofrequency $\Omega$ and the wrong radial drift $\delta\dot s$ of every orbit. All codes that read the file
are affected, and the losses need not agree between coordinates, because Boozer coordinates exist only for $R = 0$. At
the start and at the end of each run SIMPLE prints the root mean square of $\delta\dot s$ relative to that of the grad-B
drift, stores it in `results.nc` as `equilibrium_radial_current`, and warns above 1 %. No setting turns the
warning off.

VMEC solves $R = 0$ for the modes of the file in the angle $\theta + \lambda$ of straight field lines. The metric
couples them to higher modes, where $R$ remains. The tables `bsubumnc` and `bsubvmnc` of the file do not show it, since
VMEC cuts them off at the modes of $\lambda$. For a VMEC file above 1 % libneo solves the same equation again with half
as many modes more plus three, on the surfaces and with the $\iota$ of the file. The field changes by

$$\frac{\lVert\delta\mathbf B\rVert}{\lVert\mathbf B\rVert} =
\sqrt{\frac{W(\lambda) - W(\lambda^*)}{W(\lambda^*)}},\qquad W = \int B^2\,dV,$$

since $\lambda^*$ minimises $W$. libneo takes $\lambda^*$ only if $R$ falls on every surface, measured on another grid
than that of the solution, and prints the change of the field and the drift that is left. Where surfaces cross, the
field of the file is kept. The error of the surfaces remains, so solving the equilibrium with more modes is better.

Against the field of the coils in 272 vacuum equilibria of QUASR devices, the median error of the radial grad-B drift
falls from 28.5 to 4.1 % in files with 5 poloidal modes, and from 12.7 to 1.2 % with 8.

`remove_radial_current = .false.` keeps the field of the file, for example to compare with other codes. SIMPLE then
traces such a selection of markers with $\lambda^*$, in the coordinates of the run, and writes
`loss_error_equilibrium.dat` with $\Delta$ and its error. Alphas of 3.5 MeV lost of 2048 within 10 ms:

| Equilibrium | Poloidal modes | Radial current | Lost, flux | Lost, Boozer | Without the current, flux | Without the current, Boozer |
|---|---|---|---|---|---|---|
| Landreman-Paul QA, published file | 5 | 3.6 % | 151 | 152 | 112 | 111 |
| solved with more modes | 8 | 0.3 % | 113 | 113 | | |
| solved with more modes | 11 | 0.3 % | 114 | 114 | | |
| quasi-axisymmetric, $\beta = 0.5$ %, published modes | 5 | 2.7 % | 243 | 263 | 193 | 195 |
| solved with more modes | 8 | 0.5 % | 198 | 198 | | |
| solved with more modes | 11 | 0.3 % | 205 | 205 | | |

More surfaces in the equilibrium do not reduce the radial current.

**Canonical flux instead of Boozer coordinates.** Boozer coordinates leave out the covariant component $B_s$, which
vanishes without pressure gradient. SIMPLE prints a bound of the relative change of the radial drift. If this bound or
the radial current exceeds 0.1 % in a run from an equilibrium file, SIMPLE traces such a selection of markers with
$2N$ steps, or twice as many as these need, in canonical flux coordinates, and writes `loss_error_radial.dat` with
$\Delta$ and its error. A warning follows if $|\Delta|$ exceeds both $\varepsilon$ and twice its error. $\Delta$ contains
the effect of $B_s$ and that of $R$ on the transformation, which the table above separates. In ten equilibria with
$\beta$ of 1 to 5 % it agrees with complete runs of 4096 alphas for 100 ms in both coordinates, for example
$-12.5 \pm 0.6$ against $-12.0 \pm 0.6$ percentage points in the one with the largest change. A Boozer chartmap
contains neither $B_s$ nor $R$, so only the bound is printed there.

**Unresolved fields.** If the pilot does not reach $\varepsilon$ with nine times as many steps, the grid does not
resolve the field for some of the markers. SIMPLE prints their fraction, which also bounds the error of the losses,
and stops. With `allow_poor_equilibrium = .true.` it goes on with the fewest steps whose error is at most twice the
smallest one, and warns.

The default $\varepsilon = 1/(4\sqrt n)$ is half the largest statistical error of a loss fraction from $n$ markers.
At a given cost $nN$ the total error is smallest there, because the statistical variance falls as $1/n$ and the
squared error of the step as $1/N^4$.

**Field table.** Every orbit follows the spline table of its canonical field, and conserves its energy also in a wrong
table. At the start of a run from a VMEC file SIMPLE compares the table with the file at 4096 points of the plasma. It
prints the mean error of $|B|$, relative, and that of the parallel drift $\rho\,\mathbf h\cdot\nabla\times\mathbf h$
with the gyroradius $\rho$ of the full speed and $\mathbf h = \mathbf B/B$. It warns when one exceeds $\varepsilon$. In
flux and Boozer coordinates the grid of the angles is as fine as the radial drift needs: SIMPLE starts from `multharm`
nodes per VMEC mode and adds nodes until splines through them agree with splines through twice as many in the
derivative of $|B|$ along the angles within 0.2 % (root mean square, mean over eight surfaces). The error of the table
is then at most 0.21 %, if every harmonic of $|B|$ has more than two nodes per period. At high $\beta$ these angles are compressed. With
`multharm = 5` alone this error is 28 % in a quasi-axisymmetric equilibrium with $\beta = 5$ %, and its losses in 20 ms are 20 % too
low. The losses of 4096 alphas in 100 ms then differ between flux and Meiss coordinates by 0.27 percentage points in the
root mean square over the 80 equilibria, of which chance gives 0.18. The rest is the accepted error of the steps: with
$\varepsilon/16$ the eight largest differences relative to chance fall below 2.5 standard errors. The grid stops at eight times its first size, with
a warning. Meiss coordinates (`integ_coords = 3`) are not compressed. Increase `multharm`, or in Meiss and Albert
coordinates `canonical_grid_ntheta` and `canonical_grid_nphi`, until the warning is gone. Boozer coordinates leave out
the radial covariant component of $\mathbf B$ on purpose, so only $|B|$ is compared there.

These estimates are proved in [simple-formal](https://github.com/itpplasma/simple-formal), the frequency error for the
linearized motion and the energy to first order in $a$.

RK4 and symplectic Euler start from their limits below, Pauli particles from $h\omega = 0.4$ and full orbits from the
limit of the gyration. Runs with a wall, orbit output, classification or tallies take at least 256 steps, and so do
RK45, the test field and SPECTRE fields, for which $\omega$ is not computed.

Alphas in ConStellaration equilibria at 0 to 5 % beta (`tools/step_survey.py`), 1024 markers from $s = 0.3$, or 2048
for 100 ms, without the check of the losses. The energy change is a mean over the confined markers. The same markers
with $4N$ steps give the last column. *Grid warning* counts fields whose angles are not resolved at eight times the first
grid. The devices of the rows with $\varepsilon$ = 7.8e-3 and 5.5e-3 were not used to develop the rule.

| Coordinates | Accepted | Time | Runs | Grid warning | N, median, largest | Energy change / accepted, median, 95 %, largest | More lost than with finer steps |
|---|---|---|---|---|---|---|---|
| Boozer | 7.8e-03 | 1 ms | 79 | 9 | 47, 202 | 0.24, 0.50, 0.71 | +0.03 ± 0.06 % |
| Boozer | 7.8e-03 | 10 ms | 79 | 9 | 57, 359 | 0.26, 0.76, 0.97 | +0.19 ± 0.06 % |
| Boozer | 5.5e-03 | 100 ms | 31 | 6 | 87, 540 | 0.19, 0.37, 0.54 | +0.11 ± 0.05 % |
| Boozer | 1.0e-03 | 1 ms | 96 | 13 | 122, 920 | 0.33, 0.51, 0.94 | -0.07 ± 0.04 % |
| Boozer | 2.5e-04 | 1 ms | 96 | 13 | 240, 1822 | 0.35, 0.50, 0.72 | -0.02 ± 0.04 % |
| Canonical flux | 7.8e-03 | 1 ms | 79 | 9 | 47, 312 | 0.23, 0.67, 0.86 | +0.12 ± 0.06 % |
| Canonical flux | 7.8e-03 | 10 ms | 79 | 9 | 57, 375 | 0.18, 0.42, 0.65 | +0.15 ± 0.06 % |
| Canonical flux | 5.5e-03 | 100 ms | 31 | 6 | 83, 596 | 0.16, 0.36, 0.40 | +0.29 ± 0.05 % |
| Canonical flux | 1.0e-03 | 1 ms | 96 | 13 | 125, 1785 | 0.29, 0.48, 0.73 | +0.03 ± 0.04 % |
| Canonical flux | 2.5e-04 | 1 ms | 96 | 13 | 204, 1740 | 0.29, 0.54, 0.84 | -0.03 ± 0.04 % |
| Meiss | 7.8e-03 | 1 ms | 79 | 0 | 80, 344 | 0.25, 0.48, 0.54 | +0.08 ± 0.05 % |
| Meiss | 7.8e-03 | 10 ms | 79 | 0 | 93, 342 | 0.24, 0.52, 0.71 | +0.17 ± 0.06 % |
| Meiss | 5.5e-03 | 100 ms | 31 | 0 | 128, 485 | 0.20, 0.52, 0.61 | +0.25 ± 0.05 % |
| Meiss | 1.0e-03 | 1 ms | 96 | 0 | 251, 1120 | 0.31, 0.50, 0.56 | +0.08 ± 0.04 % |
| Meiss | 2.5e-04 | 1 ms | 96 | 0 | 495, 2252 | 0.31, 0.51, 0.64 | +0.04 ± 0.04 % |

The energy changes by less than $\varepsilon$ in all runs. The losses are too large by up to 0.3 % in the mean at the
default $\varepsilon$, and by nothing measurable at $\varepsilon = 10^{-3}$. In Boozer coordinates, with
65536 markers and 100 ms, the losses of four published devices between 0.4 and 30 % change by at most 0.05 ± 0.05 %
when the 32 to 143 steps are refined.

`tools/loss_fraction.py` chooses the settings from the error you accept and prints error bands:

```console
$ python tools/loss_fraction.py build/simple.x simple.in --error 0.03
npoiper2 = 56, ntestpart = 929
lost fraction       0.2530
statistical band    0.2253 to 0.2822 (95 %)
effect of the step  -0.0086 to +0.0107 (95 %)
```

It takes twice the step limit of the field, finds the number of markers from a pilot run and traces the same
markers once more at half the step count. The second band limits the change of the loss fraction between the
two runs. The tool keeps `integmode = 23` (RK4) and the GPU keys of `simple.in`: with
`gpu_mode = 'production'` it traces on the GPU. Errors of the equilibrium and of the guiding-centre model are not
included. The tool is for collisionless guiding centres.

$R_0$ is the major radius of the equilibrium (`src/params.f90`, `params_init`).
The default integrator is the implicit midpoint rule (`integmode = 3`). It is of
second order. With a given `npoiper2` SIMPLE stops guiding-centre runs with fewer steps than the bounce frequencies
and the field lines need for `step_error` (section Automatic step), and names the smallest $N$. For symplectic Euler
it demands

$$N \ge \frac{2\pi R_0}{0.4}\,\max\sqrt{\frac{1}{2B}\left|\frac{\partial^2 B}{\partial l^2}\right|},$$

with the distance $l$ along the field line and the maximum over $0.01 \le s \le 0.99$. The root is the
rate $\omega/v$ at which a particle oscillates in a well of $B$ or leaves a maximum. The midpoint rule changes this
rate by $(h\omega)^2/12$, at most 1.3 % at the limit $h\omega = 0.4$, and its equations can have several solutions
for $h\omega > 2$. The limit depends on the field alone. Confined fraction of 1024 alphas (3.5 MeV, start at $s = 0.3$) after 0.1 s in
devices scaled to a minor radius of 1.7 m:

| Field | limit | $N=12$ | 16 | 24 | 32 | 48 | 64 | 96 |
|---|---|---|---|---|---|---|---|---|
| tokamak, up-down asymmetric | 3 | 0.945 | 0.945 | 0.945 | 0.945 | 0.945 | 0.945 | 0.945 |
| heliotron, 4 periods | 12 | 0.760 | 0.760 | 0.760 | 0.760 | 0.760 | 0.760 | 0.760 |
| NCSX | 25 | 0.463 | 0.674 | 0.734 | 0.735 | 0.737 | 0.737 | 0.737 |
| CTH | 28 | 0.509 | 0.595 | 0.601 | 0.602 | 0.602 | 0.602 | 0.602 |
| quasisymmetric, 3 periods | 28 | 0.623 | 0.719 | 0.749 | 0.749 | 0.749 | 0.749 | 0.749 |
| W7-X without coil ripple | 31 | 0.446 | 0.672 | 0.883 | 0.903 | 0.909 | 0.916 | 0.910 |

Meiss and Albert coordinates can need more steps, because field lines are not straight in them. Neighbouring
field lines $d\vartheta/d\varphi = h^\vartheta/h^\varphi$ separate in $\vartheta$ at the rate
$h^\varphi\,\partial_\vartheta(h^\vartheta/h^\varphi)$, with the contravariant components $h^i$ of the field
direction. The midpoint map is chaotic if a step does not resolve this rate. SIMPLE therefore also needs

$$N \ge \frac{2\pi R_0}{0.15}\,\max\left|h^\varphi\frac{\partial}{\partial\vartheta}\frac{h^\vartheta}{h^\varphi}\right|.$$

for symplectic Euler, and for the midpoint rule in all but the fraction $\varepsilon$ of $0.1 \le s \le 0.9$.
The rate is zero in canonical flux and Boozer coordinates. Lost particles of 2048 alphas after 5 ms, start at
$s = 0.5$, devices scaled to a minor radius of 1.7 m:

| Field | Coordinates | limit | $N=24$ | 32 | 40 | 48 | 64 | 256 |
|---|---|---|---|---|---|---|---|---|
| quasi-isodynamic, 2 periods, $\beta$ = 0.5 % | flux | 20 | 182 | 180 | 182 | 182 | 182 | 180 |
| | Meiss | 44 | 212 | 182 | 178 | 179 | 180 | 180 |
| | Albert | 46 | 212 | 182 | 179 | 179 | 180 | 180 |
| quasi-isodynamic, 3 periods, $\beta$ = 3.75 % | flux | 32 | | 2 | 2 | 2 | 2 | 2 |
| | Meiss | 39 | | 14 | 6 | 2 | 2 | 1 |
| | Albert | 50 | | 11 | 5 | 2 | 1 | 1 |

Coil ripple raises the limit: W7-X with coils needs 74. In ten such ladders the losses at the limit are
up to 1.5 percentage points above those at small steps, and at twice the limit the difference is within the
statistical error. `npoiper2 = 0` avoids this error by measuring it in the field of the run.

Symplectic Euler (`integmode = 1` and `2`) is of first order. At the limit it loses more alphas than the midpoint
rule, for example 206 instead of 182 of 2048 in the 2-period field above at $N=24$. SIMPLE warns above
$h\omega = 0.06$, where the difference is within the statistical error.

`cpu_method = 'midpoint'` (default) steps 4 to 16 markers at once in the vector registers and evaluates the
field in single precision. The state stays in double precision, and steps with $s < 0.01$, at the edge or without
convergence are done in double precision. It applies to plain loss runs in canonical flux, Boozer,
Meiss and Albert coordinates. Collisions act in the same vectors (`collision_interval`). Runs with a wall, a radial electric field, orbit output, classification or
tallies, and `cpu_method = 'midpoint64'`, take the double-precision step. The rounding errors of $n$ steps add up like a random walk to
$1.2\cdot 10^{-7}\sqrt{n}$ in $s$, $3\cdot 10^{-5}$ after 1 ms with 256 steps and $9\cdot 10^{-4}$ after 1 s. 512 alphas for 3 ms on 5 threads of a
Ryzen 9 5950X:

| Coordinates | `midpoint64` | `midpoint` |
|---|---|---|
| canonical flux | 17.0 s | 2.9 s |
| Boozer | 13.6 s | 2.3 s |
| Meiss | 24.6 s | 3.0 s |

Full orbits (`orbit_model = 7`) and Pauli particles (`orbit_model = 8`) in Boozer coordinates (`orbit_coord = 1`)
step in the same way. The flux coordinates that locate the field are predicted from the last step and corrected by
Newton iterations to $10^{-5}$ of the minor radius. Their error does not accumulate. The difference from
`cpu_method = 'midpoint64'`, $6\cdot 10^{-6}$ in $s$ after 20 us for full orbits with 4096 steps, is below that from halving
the step, $2\cdot 10^{-5}$. 256 full orbits for 1 ms in W7-X with 4096 steps take 1.8 s instead of 27.6 s on 8 threads of a
Ryzen 9 5950X.

### Explicit methods

`integmode = 23` steps explicitly and restores the energy after each step. `rk_table` selects the coefficients:

| `rk_table` | Order | Field evaluations per step | Source |
|---|---|---|---|
| `bogacki-shampine3` | 3 | 3 | Bogacki and Shampine 1989 |
| `rk4` | 4 | 4 | the classical method |
| `cash-karp5` | 5 | 6 | Cash and Karp 1990 |
| `dopri5` | 5 | 6 | Dormand and Prince 1980 |
| `tsit5` | 5 | 6 | Tsitouras 2011 |
| `vern6` | 6 | 8 | Verner 2010 |
| `vern7` | 7 | 9 | Verner 2010 |
| `dop853` | 8 | 12 | Dormand and Prince 1980, Hairer, Norsett and Wanner 1993 |

All take fixed steps in all coordinates, on the CPU and the GPU, with the field in single precision and the
state in double precision. The coefficients of `vern6` reach 207 and
cancel, so its rounding error is 15 to 50 times that of the others, $2\cdot 10^{-5}$ in the position after 10 µs. It
lost 566 of 2048 alphas within 1 s in ARIES-CS, where the others lost 550 or 551. SIMPLE warns if it traces for more than 10 ms.

The error of the invariants grows with the trace time, unlike that of the midpoint rule. `npoiper2 = 0` takes the fewest
steps that meet two conditions with the accepted error $\varepsilon$ = `step_error`:

1. **From the field.** A step multiplies the oscillation $\mathrm e^{\mathrm i\omega t}$ by $R(\mathrm i y)$ with
   $y = h\omega$, the stability polynomial $R$ of the method and the rate $\omega$ above. The mean over the markers obeys

$$\left\langle\min\left(1,\; e_R(y) + \frac{\omega T}{2y}\,\bigl||R(\mathrm i y)|^2 - 1\bigr|\right)\right\rangle \le \varepsilon .$$

   $e_R$ bounds the relative error of the bounce frequency at any trace time $T$, with the energy restored after each step.
   The second term is the energy that is put back during the run. It shifts a marker in $s$ by at most half of it
   (condition 2).
2. **From the orbits.** A pilot without the restoration measures the energy error $\delta$ of the steps in the field of
   the run, where harmonics of the oscillation count as well. Restoring the energy leaves the shift
   $\delta\,\rho R/(\iota a^2)$ in $s$, with the gyroradius $\rho$, and at most $0.5\,\delta$ counts. Its mean over the
   markers, extrapolated linearly to the end of the run, stays below $\varepsilon/2$.

SIMPLE stops if a given `npoiper2` violates the first condition. The automatic step starts at 16 steps per $2\pi R_0$ also
where both conditions allow fewer, and a given `npoiper2` below that causes a warning. With fewer steps passing alphas
meet the ripple of $B$ at the same phase in every step, so that their radial drift does not average out. Lost of 2048
alphas after 1 ms in the quasi-isodynamic field `071_QI_nfp1_beta1`, started at $s = 0.49$ and traced in reference
coordinates:

| Steps per $2\pi R_0$ | 6 | 8 | 10 | 12 | 16 | 64 |
|---|---|---|---|---|---|---|
| `rk4` | stops | stops | 596 | 551 | 532 | |
| `cash-karp5` | 620 | 561 | 546 | 534 | 529 | |
| `vern7` | 903 | 737 | 619 | 554 | 532 | |
| `dop853` | 863 | 626 | 550 | 533 | 532 | 532 |

Of 1024 alphas from $s = 0.5$, `dop853` loses as many as with 96 steps from 4 steps on in a quasi-axisymmetric and from 8
steps on in a quasi-helical field. In ARIES-CS it loses 159, 114, 103, 107 and 108 with 4, 8, 12, 16 and 96 steps.

| `rk_table` | bound $e_R(y)$ | up to $y$ |
|---|---|---|
| `bogacki-shampine3` | $0.119\,y^2 + 0.305\,y^4$ | 1 |
| `rk4` | $0.0231\,y^4 + 0.0334\,y^6$ | 1 |
| `cash-karp5` | $0.00252\,y^4 + 0.0049\,y^6$ | 1.5 |
| `dopri5` | $0.00696\,y^4 + 0.0133\,y^6$ | 1.5 |
| `tsit5` | $0.00341\,y^4 + 0.00649\,y^6$ | 1.5 |
| `vern6` | $5.1\cdot10^{-5}y^6 + 6.25\cdot10^{-5}y^8 + 2.5\cdot10^{-10}$ | 1.5 |
| `vern7` | $9.08\cdot10^{-6}y^6 + 1.77\cdot10^{-5}y^8$ | 1.5 |
| `dop853` | $2.94\cdot10^{-7}y^8 + 2.52\cdot10^{-7}y^{10}$ | 1.5 |

A marker with a larger $y$ counts as wrong. `test_explicit_tables` compares the bounds with long traces of an oscillation.
The bounds are proved in [simple-formal](https://github.com/itpplasma/simple-formal) (`bounceRate_rk4` and the others) for a
linear oscillation around a minimum of $B$. The shift in $s$ is not part of the proof, which is why the pilot measures it.

Steps per turn for 2048 alphas ($\varepsilon = 0.0055$) in Boozer coordinates after 10 ms:

| Field | Method | condition 1 | both |
|---|---|---|---|
| W7-X, reactor size | `rk4` | 90 | 292 |
| | `dopri5` | 46 | 126 |
| | `dop853` | 15 | 51 |
| ARIES-CS | `rk4` | 19 | 50 |
| | `dopri5` | 10 | 26 |
| | `dop853` | 4 | 12 |

### Comparison of the integrators

Use the midpoint rule for alpha losses. It needs the fewest steps for a given error of the symplectic methods,
and it alone keeps its step limit for long traces. Alphas of 2048 that are lost in one run but not in the midpoint
run with 256 steps, after 5 ms in canonical flux coordinates, only in the run + only in the reference:

| Field | Method | $N=24$ | 32 | 48 | 64 | 128 | 256 |
|---|---|---|---|---|---|---|---|
| quasi-isodynamic, 2 periods, $\beta$ = 0.5 %, 180 lost | midpoint | 6+4 | 3+3 | 2+0 | 2+0 | 0+0 | |
| | Euler, `integmode = 1` | 51+25 | 41+20 | 29+15 | 23+14 | 13+6 | 5+4 |
| | Euler, `integmode = 2` | 53+26 | 42+23 | 22+13 | 18+12 | 8+9 | 3+3 |
| | RK4 | 0+0 | 0+0 | 0+0 | 0+0 | 0+0 | 0+0 |
| quasi-isodynamic, 3 periods, $\beta$ = 2.5 %, 142 lost | midpoint | | 5+3 | 2+2 | 1+1 | 2+0 | |
| | Euler, `integmode = 1` | | | | 8+9 | 2+7 | 5+3 |
| | Euler, `integmode = 2` | | | | 13+5 | 5+2 | 1+2 |
| | RK4 | | 2+1 | 4+2 | 2+2 | 3+1 | 3+1 |

An Euler step is not cheaper than a midpoint step in double precision, and the same error takes 4 to 10 times as many steps.
Tracing time in s for 1024 alphas and 10 ms in a W7-X field of reactor size on 8 threads of a Ryzen 9 5950X,
without / with collisions, 256 steps, `relerr = 2.5d-8` for RK45:

| Method | Boozer | canonical flux | Meiss | Albert |
|---|---|---|---|---|
| midpoint, single precision (default) | 3.5 / 4.3 | 7.2 / 6.2 | 6.6 / 8.2 | 6.8 / 8.4 |
| RK4, `integmode = 23` | 4.6 / 8.5 | 6.2 / 12.3 | 15.7 / 16.1 | 8.0 / 15.9 |
| midpoint, double precision | 31 / 55 | 37 / 60 | 69 / 98 | 53 / 80 |
| Euler, `integmode = 1` | 33 / 37 | 41 / 45 | 61 / 76 | 55 / 58 |
| Euler, `integmode = 2` | 37 / 36 | 43 / 51 | 67 / 76 | 57 / 61 |
| RK45, `integmode = 0` | 103 / 75 | 64 / 90 | 98 / 105 | 86 / 109 |

Beyond guiding centres, 128 alphas for 0.5 ms in W7-X take 0.22 s as guiding centres (midpoint, double precision, 128 steps),
0.73 s as Pauli particles (512 steps) and 6.2 s as full orbits (4096 steps).

### GPU

`gpu_mode = 'production'` traces with `gpu_method = 'auto'`: the midpoint rule in Boozer, canonical flux,
Meiss and Albert coordinates and RK4 in reference coordinates. Both evaluate the field in single precision
and keep the state in double precision. The midpoint step takes two field evaluations and falls back to
double precision for $s < 0.01$. `gpu_method = 'rk4'` is
RK4 as above. Lost fraction and kernel time on an RTX 5060 Ti for alphas (3.5 MeV, start at $s = 0.3$) in
Boozer coordinates:

| Field | Time | Markers | Midpoint, `npoiper2` | lost | time | RK4, `npoiper2` | lost | time |
|---|---|---|---|---|---|---|---|---|
| W7-X with coils | 10 ms | 32768 | 74 | 24.3 % | 10 s | 80 | 24.2 % | 19 s |
| | | | 148 | 24.2 % | 18 s | 160 | 24.4 % | 37 s |
| | 100 ms | 32768 | 74 | 29.6 % | 86 s | 127 | 29.6 % | 280 s |
| | 1 s | 4096 | 74 | 31.6 % | 203 s | 192 | 31.5 % | 600 s |
| quasisymmetric, 3 periods | 10 ms | 32768 | 28 | 24.4 % | 3 s | 26 | 24.4 % | 3 s |
| | 100 ms | 32768 | 28 | 24.5 % | 29 s | 40 | 24.5 % | 48 s |
| | 1 s | 16384 | 28 | 24.4 % | 183 s | 64 | 24.3 % | 390 s |

The double-precision midpoint rule loses 7966 instead of 7969 markers in W7-X after 10 ms and takes 79 s.

### Coordinates

RK4 needs no canonical coordinates. In VMEC and reference coordinates (`integ_coords = 1` or `5`)
`integmode = 23` steps the general guiding-centre equations and keeps the magnetic moment, and
`orbit_coord = 3` steps the position there in Cartesian coordinates. CPU time and median end point
difference of 64 alphas after 10 µs in a quasi-helical reactor from RK45 with a tolerance of 1e-13 in the same
coordinates, with 256 steps:

| Coordinates | CPU time (s) | Difference |
|---|---|---|
| Boozer (2) | 0.04 | |
| Canonical flux (0), Meiss (3) | 0.06 | 2e-8 |
| Albert (4) | 0.08 | |
| Reference (5) | 0.16 | 4e-10 |
| Reference (5), Cartesian position | 0.53 | 6e-8 |
| VMEC (1) | 1.5 | 6e-7 |

`integ_coords = 1` differentiates the VMEC field numerically. `integ_coords = 5` splines the same field and
is the faster and more accurate choice.

### Adaptive methods and Euler

RK45 (`integmode = 0`), Gauss-Radau (20), Bulirsch-Stoer (21), Cash-Karp in canonical variables (22) and TDRK (25)
choose their steps from the tolerance `relerr`, within intervals of the largest accurate step of `cash-karp5`. Runs with
collisions, a wall, orbit output or classification keep 256 intervals. `loss_error.dat` compares the losses with those at
1/32 of the tolerance.

The error of a step in the angles and the pitch $\lambda$ is at most `relerr` times $|y| + |h\,\dot y| + 1$. The angles are
kept below $\pi$ at the start of each interval. For steps up to $h\omega = 1$ RK45 changes the energy of an oscillation over the
trace time by less than the part $\varepsilon$ of the energy of the marker if

$$\mathtt{relerr}\;\omega T \le \frac{\ln(1+\varepsilon)}{1.75\left(2 + \sqrt{1 + (2+\pi)^2}\right)}
= \frac{\ln(1+\varepsilon)}{12.7} .$$

This holds where the marker would oscillate over 1 rad and more with its whole energy, not in short ripples, where the
comparison of the losses is the only check. The proof is `tolerance_of_code` in
[simple-formal](https://github.com/itpplasma/simple-formal). Methods in canonical variables need a tolerance smaller by the
ratio of $p_\varphi$ to its kinetic part, since the flux cancels in the parallel velocity. They use the same
limit without a proof. `relerr = 0` takes it, at most `1e-6`, and SIMPLE stops at a larger tolerance. The GPU run that loads only
the compact table does not check this. Loss of 1024 alphas
with RK45 minus the loss with 1024 midpoint steps, in percentage points, from 12 devices, tolerances
from $10^{-3}$ to $10^{-10}$ and 1 to 100 ms:

| $\mathtt{relerr}\;\omega T$ | cases | mean | lowest | highest |
|---|---|---|---|---|
| below $10^{-3}$ | 113 | 0.0 | -0.7 | +0.3 |
| $10^{-3}$ to $10^{-2}$ | 52 | 0.0 | -0.8 | +0.6 |
| $10^{-2}$ to $10^{-1}$ | 59 | +0.2 | -1.3 | +2.7 |
| $10^{-1}$ to 1 | 60 | +0.5 | -1.4 | +9.6 |
| above 1 | 101 | +8.2 | -3.6 | +66.0 |

For symplectic Euler (`integmode = 1`, the default until December 2026) the limit is necessary but
not sufficient. It is of first order and can report spurious losses at 256 steps. Lost fraction of 1024 alphas
(3.5 MeV, start at $s = 0.3$) after 1 s in the coil field of the ATEN stellarator:

| `npoiper2` | 128 | 256 | 512 | 1024 | 2048 |
|---|---|---|---|---|---|
| midpoint | 0 | 0 | 0 | 0 | not run |
| Euler | 0.180 | 0.134 | 0.027 | 0.002 | 0 |

To check a coarser step, run the same `start.dat` at two values of `npoiper2`
and compare the loss statistics at the full trace time:

```bash
python tools/step_convergence.py coarse/times_lost.dat fine/times_lost.dat
```

The tool bounds the bias of the coarse step with 95 % probability for any number of markers. The bound
uses the number of markers that change between lost and confined. Chaotic orbits change in both
directions and cancel. `--error 0.01` sets the bias you accept, by default the 95 % Monte Carlo error.
`--markers 0.01 --loss 0.1` prints the markers for a Monte Carlo error of 0.01 at a loss fraction of
0.1, here 3458.

A full orbit (`orbit_model = 7`) must resolve the gyration. The Boris scheme stays bounded
at every step, but it takes the field on a gyration circle that is too large by the factor

$$\sqrt{1 + (\pi R_0/(N\rho_L))^2},$$

with the Larmor radius $\rho_L$ of the full velocity. This is exact in a uniform field. SIMPLE
stops when the excess is above 10 % at a start point and names the smallest $N$. For 3.5 MeV
alphas in W7-X scaled to 1.7 m and 5.9 T this is about 3000. Lost markers out of 256 in 1 ms,
and markers whose outcome differs from $N = 8192$:

| $N$ | 256 | 512 | 1024 | 2048 | 4096 |
|---|---|---|---|---|---|
| excess | 439 % | 183 % | 66 % | 20 % | 5 % |
| lost ($N = 8192$: 43) | 41 | 43 | 42 | 37 | 41 |
| different outcome | 20 | 16 | 17 | 12 | 4 |

The Pauli particle (`orbit_model = 8`) is unstable for large steps. SIMPLE stops
unless

$$N \ge \pi\sqrt{N_\mathrm{fp} R_0/\rho_L},$$

with the number of field periods $N_\mathrm{fp}$ and the Larmor radius $\rho_L$ of
the full velocity at the start point. Below this limit the gyration per step
can resonate with the field period, and markers are then lost spuriously. For 3.5 MeV alphas at
5.9 T, W7-X scaled to 1.7 m minor radius needs 141 steps, a vacuum heliotron with
19 field periods and aspect ratio 10.5 needs 270, and a device with four field
periods and aspect ratio 73 needs 328.

The limit contains only one scale of the field. The stable step count is 0.3 to 1.8
times the limit in nine equilibria. Before tracing, SIMPLE therefore pushes up to 128
markers of the run over 200 field periods with $v_\perp$ increased by $0.02\,v$. If the
gyration of one of them grows above $0.1\,v$ inside the plasma, SIMPLE stops and names a
step count at which none does. W7-X as above needs 187 steps, an elongated tokamak with
up-down asymmetry needs 110 where the limit is 63. The test takes about 1 s.

The $v_\perp$ of a Pauli particle is the drift velocity, of order $v\rho_L/R_0$.
Neighbouring field lines that approach and separate along the orbit can also excite the
undamped odd-even mode of the Boris scheme, a spurious gyration in which $v_\perp$
alternates in sign between steps. A variation of $|B|$ alone does not excite it. When
the alternating part exceeds $0.1\,v$, SIMPLE restarts the particle on its guiding centre
with the same energy and magnetic moment. The restarts are counted as `cpp_restart` in
the progress line. Many of them mean that the step is too large.

The Boris scheme is not symplectic. Its error of order $1/N^2$ makes orbits drift
radially, and the drift averages out only in a field with stellarator symmetry,
$B(s,-\vartheta,-\varphi)=B(s,\vartheta,\varphi)$. SIMPLE warns when $|B|$ deviates
from it by more than $10^{-3}$. In a tokamak with up-down asymmetric shape, 1024
alphas lose 5.5 % in 0.1 s as guiding centres, 8.8 % as Pauli particles with
$N=256$ and 5.6 % with $N=512$. The error grows with the trace time: in an asymmetric heliotron
Pauli particles with $N=512$ lose 25 % in 0.1 s, as guiding centres do, but 61 % in 1 s, where
guiding centres still lose 25 %. Such fields need the symplectic guiding centre (`orbit_model = 0`)
for long times, or a convergence test in $N$ over the full trace time.

## LCFS event location

A symplectic step that leaves $s = 1$ is shortened to the crossing by a
bracketed root search.

| Key | Default | Meaning |
|---|---|---|
| `boundary_event_fraction_tolerance` | `-1d0` | width of the bracket in units of one step; `-1` uses `max(1d-12, 10*relerr)` |
| `boundary_event_radial_tolerance` | `-1d0` | radial residual in integration coordinates; `-1` uses `max(1d-10, 10*relerr)` |

Positive values refine the event independently of `relerr`
(`src/orbit_symplectic.f90`).

## Failed implicit steps

`symplectic_newton_warning_mode` (default `.true.`) decides what happens when
a Newton solve reaches its iteration limit.

- `.true.`: SIMPLE accepts a finite final correction within 100 times the
  requested tolerance (10 times for SPECTRE). A step that still fails goes
  through the recovery sequence in {doc}`/model/integrators`. A marker whose
  recovery is exhausted ends with a numerical exit code (101–105, see
  {doc}`/user-guide/outputs`).
- `.false.`: the marker ends at the first exhausted recovery. Use this for
  strict diagnostic runs.

## STL wall query radius

With `wall_input` set, `wall_query_min_rho` accepts `-1` or a chart radius in
`[0, 1)`. A positive cutoff skips chords whose accepted endpoint is at or below
that radius. A value of `0` queries every accepted chord. The default `-1`
uses the last closed flux surface radius from the chart's `rho_lcfs` attribute.
If the attribute is absent, every accepted chord is queried.

The flux-surface cutoff suppresses spurious wall intersections from chords
joining points inside the plasma. When STL facets touch or cross that flux
surface, set the cutoff below their minimum chart radius with a margin for the
integration step.

## Canonical-map grid (Meiss, Albert)

| Key | Default | Meaning |
|---|---|---|
| `canonical_grid_nr`, `canonical_grid_ntheta`, `canonical_grid_nphi` | 62, 63, 64 | grid of the canonical transformation and field splines; each 6–512, product $\le 2\,097\,152$ |
| `canonical_ode_relerr` | `1d-11` | tolerance of the radial transformation ODE |

The product limit guards allocation size; host and device memory must still
hold the quintic splines. NVHPC builds raise the ODE tolerance to at least
$10^{-8}$ on slices where the covariant toroidal field component is near zero,
to avoid step-size underflow there (`src/field/field_can_meiss.f90`).

## Random streams

With `deterministic = .true.`, each marker draws from its own stream, seeded
from `ran_seed` and the marker identity $n = n_0 + i$: $n_0$ is
`particle_index_offset` and $i$ the one-based row in `start.dat` (for
`startmode = 4`, the original row stored in `batch.dat`). The same marker
receives the same collision kicks for any thread
count and for native or external sharding. For a contiguous external shard,
set `particle_index_offset` to the number of rows before the shard (default
0); $n$ must lie in $[1, 2\,147\,483\,646]$. A reordered or non-contiguous
subset must keep the original row numbers. Distinct streams are not a proof
of statistical independence.

Without `deterministic` the run draws a new seed and uses it in the same way.
`results.nc` keeps it, so that `tools/repeat_run.py` can repeat every run.

Batch draws (`batch_size`) use `ran_seed` also without `deterministic`.
Collision substeps are chosen automatically; their bounds are in
{doc}`/model/collisions`.

## Particle energy, Lorentz collisions and radial potential

- `particle_energy_eV` (default `-1`) sets the energy directly. With `-1` the
  energy is `3.5d6/facE_al` eV. A nondefault `facE_al` must agree with an
  explicit energy, otherwise input validation fails.
- `collision_model` (default `'full'`): `'lorentz_nustar'` selects
  monoenergetic pitch-angle scattering for `swcoll = .true.`; requires
  `nu_star_standard >= 0`, `lorentz_major_radius_cm > 0` and nonzero
  `lorentz_iota`, with `nu_star_standard = R0*nu/(abs(iota)*v0)`. `p_abs`
  stays unchanged. See {doc}`/model/collisions`.
- `thermal_stop_factor` (default `0`, disabled) stops a collisional marker
  once its energy falls below `thermal_stop_factor` times the local main-ion
  temperature `Ti1(s)`, as ASCOT5's `ENDCOND_MIN_THERMAL`. Such a marker has
  joined the thermal population: it counts as confined from that time on,
  with orbit-exit code 5.
- `radial_electric_potential_slope` (default `0`) adds `Phi(s) = slope*s` to
  the Boozer canonical Hamiltonian. `Phi` is added directly to the normalized
  `H = vpar**2/2 + mu*B + Phi`, so it is in the units of `H`, and the slope is
  per unit of the Boozer radial variable `r = s` (normalized toroidal flux).
  A nonzero slope requires `integ_coords = 2` (Boozer), a symplectic
  `integmode > 0`, `orbit_model = 0`, `gpu_mode = 'off'` and
  `symplectic_newton_warning_mode = .false.` (the RK recovery of warning mode
  has no potential); other configurations stop with an error, since only the
  Boozer canonical field applies the potential.
- With `output_results_netcdf` and `output_orbits_macrostep`, `results.nc` and
  `orbits.nc` carry the effective energy, collision model and these values as
  global attributes.
