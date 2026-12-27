# penrose4alber
Is a wave spectrum stable? This code checks the Penrose stability condition of the Alber equation for a given spectrum (a priori, linear stability analysis). MATLAB, no toolboxes.

To solve the full, nonlinear Alber equation, see the companion repository **[rcn_Alber_MATLAB](https://github.com/aathanas/rcn_Alber_MATLAB)**.

## Ocean waves

```matlab
addpath spectra
sp = jonswap('Hs', 14, 'Tp', 13, 'gamma', 5);        % m, s
CheckPenroseCondition(sp.S, 1/(8*pi))
```

![JONSWAP spectra: threshold for each gamma](diagrams/jonswap_Tp_Hs.png)

A JONSWAP sea state above the curve for its $\gamma$ is unstable. The stability depends only on the intensity $\alpha$ and the peakedness $\gamma$:

![JONSWAP spectra in the (gamma, alpha) plane](diagrams/jonswap_gamma_alpha.png)

| $\gamma$ | 1 | 1.5 | 2 | 3.3 | 5 | 7 |
|---|---|---|---|---|---|---|
| Critical $\alpha$ | 0.125 | 0.056 | 0.034 | 0.0156 | 0.0088 | 0.0057 |

More values are in [critical_alpha.csv](diagrams/critical_alpha.csv). For a [Gaussian spectrum](diagrams/gaussian_width.png) the threshold is known exactly: steepness $\frac12k_0H_s = w/\sqrt2$, where $w$ is its width relative to $k_0$.

## Any spectrum

```matlab
P = @(k) 2.56/0.36 * exp(-pi*k.^2/0.36^2);
[Xstar, ~, ratio] = CheckPenroseCondition(P, 8*pi);
```

`Xstar` is the largest unstable wavenumber (empty if the spectrum is stable). `ratio` is the intensity of the spectrum relative to the threshold: it is unstable above 1.

The second argument, the target, depends on how the equation is written, with $V(x) = u(x,x)$ and $P(k) = \int \Gamma(y)\,e^{-2\pi iky}dy$:

| Equation | Target |
|---|---|
| $i u_t + p(\Delta_x - \Delta_y)u + q(V(x)-V(y))(\Gamma(x-y)+u) = 0$ | $8\pi p/q$ |
| the same with $\frac p2$ instead of $p$, as in [1] | $4\pi p/q$ |
| Deep-water waves, with the spectrum $S(k)$ of the elevation in units of $k_0$ | $1/(8\pi)$ |

If $pq < 0$ the target is negative: a spectrum with one peak is then stable, but one with two peaks can be unstable.

The derivation is in [Notes.pdf](Notes.pdf).

## Files

* `CheckPenroseCondition.m` — the check; the method is explained in the file
* `spectra/` — `jonswap`, `pierson_moskowitz`, `gaussian_spectrum` and `measured_spectrum` (from a table), in physical units
* `StabilityDiagrams.m` — produces the figures and the table in `diagrams/`
* `demo_waves.m`, `demo_Gaussian.m` — examples
* `test_penrose.m` — tests against exact results and against the eigenvalues of the linearized equation: `runtests('test_penrose')`
* `Notes.pdf`, `Notes.tex` — the condition, its derivation, and the method
* `AdaptiveSpectralHilbertTransform.m`, `hilb1.m` — Hilbert transform by Weideman's method, from [HilbertTransform](https://github.com/aathanas/HilbertTransform); only used for plots of the curves

## References
[1] A. Athanassoulis, G. Athanassoulis, M. Ptashnyk and T. Sapsis, *Strong solutions for the Alber equation and stability of unidirectional wave spectra*, Kinetic and Related Models 13(4) (2020), 703–737.
