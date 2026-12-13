# Phonon cutoff and sampling error {#reference-validation-1}

Retain occupations $0,\ldots,n_{\max}$ for each oscillator of the [two-site model](../../guide/dimer/). The Hamiltonian dimension at fixed spin counts is $4(n_{\max}+1)^2$. Diagonalization with `test/reference.jl` gives the following results.

| Cutoff per oscillator | Internal energy | Free energy | Pair structure factor |
| ---: | ---: | ---: | ---: |
| 8 | −1.390240464 | −2.629533739 | 0.327989056 |
| 12 | −1.390083137 | −2.629556301 | 0.327993124 |
| 16 | −1.390082515 | −2.629556352 | 0.327993134 |

## Distinguishing sources of error {#reference-validation-2}

Raising the cutoff from 12 to 16 changes the energy by about $6.2\times10^{-7}$. With Julia 1.12, seed 2026, 2,048 paths and grids of 8 and 16 slices, the extrapolated energy is $-1.39154\pm0.02090$ and the free energy is $-2.61905\pm0.01733$. Both differ from the cutoff-16 reference by less than one sampling standard error. Check time slicing and the finite difference in inverse temperature separately.

## Three-package comparison {#reference-validation-3}

The one-site example combines thermal FCI from the root package, the scalar bath shift and free oscillator thermodynamics. It compares the sum with the electron–phonon total. Decoupling tests also cover full and partially occupied spin sectors. Both routes use the same zero-point convention.
