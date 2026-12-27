# penrose4alber
Is a wave spectrum stable? This code checks the Penrose stability condition of the Alber equation for a given spectrum (a priori, linear stability analysis). MATLAB, no toolboxes.

```matlab
P = @(k) 2.56/0.36 * exp(-pi*k.^2/0.36^2);      % spectrum
CheckPenroseCondition(P, 8*pi)                  % target 8*pi*p/q, here p = q = 1
```

```matlab
[Xstar, ~, ratio] = CheckPenroseCondition(ConstructJONSWAP(0.03, 5), 1/(8*pi), false, linspace(1e-3, 1.5, 40), 30);
```

`Xstar` is the largest unstable wavenumber (empty if the spectrum is stable). `ratio` is the intensity of the spectrum relative to the threshold: it is unstable above 1.

## The target

| Equation, with $V(x) = u(x,x)$ | Target |
|---|---|
| $i u_t + p(\Delta_x - \Delta_y)u + q(V(x)-V(y))(\Gamma(x-y)+u) = 0$ | $8\pi p/q$ |
| the same with $\frac p2$ instead of $p$, as in [1] | $4\pi p/q$ |
| Deep-water waves, with the spectrum $S(k)$ of the elevation in units of $k_0$ | $1/(8\pi)$ |

Here $P(k) = \int \Gamma(y)\,e^{-2\pi iky}dy$.

> **Correction.** Earlier versions, and [Notes.pdf](Notes.pdf), give the target $4\pi p/q$ for the first form of the equation, and $1/(4\pi)$ for deep-water waves. The correct values are $8\pi p/q$ and $1/(8\pi)$, as in the table.

## Files

* `CheckPenroseCondition.m` — the check; the method is explained in the file
* `ConstructJONSWAP.m` — JONSWAP spectra
* `demo_Gaussian.m`, `demo_JONSWAP.m` — examples, with the threshold curves
* `test_penrose.m` — tests against exact results: `runtests('test_penrose')`
* `AdaptiveSpectralHilbertTransform.m`, `hilb1.m` — Hilbert transform by Weideman's method, from [HilbertTransform](https://github.com/aathanas/HilbertTransform); only used for the plots

## References
[1] A. Athanassoulis, G. Athanassoulis, M. Ptashnyk and T. Sapsis, *Strong solutions for the Alber equation and stability of unidirectional wave spectra*, Kinetic and Related Models 13(4) (2020), 703–737.
