# One-site polarons and bipolarons {#getting_started-1}

Fix the up and down spin populations on one site and let $N$ denote their sum. The oscillator sees a source $Ng$. Completing the square and subtracting the free oscillator gives

$$
E_N^{\rm eff}=\epsilon N+U\,\delta_{N,2}-\frac{(Ng)^2}{\omega},\qquad
2E_1^{\rm eff}-E_2^{\rm eff}-E_0^{\rm eff}=\frac{2g^2}{\omega}-U .
$$

For $\epsilon=-0.3$, $U=0.8$, $\omega=1.4$ and $g=0.7$ the binding energy is −0.1. With this convention a positive value favors placing the two electrons together.

## Setup and execution {#getting_started-2}

Use Julia 1.10 or later with standalone Opath.jl 0.1 and FeynmanVernonBath.jl 1.1. Run from the electron–phonon package directory, adjusting the dependency paths as needed.

```sh
julia --project=. scripts/setup.jl ../Opath.jl ../FeynmanVernonBath.jl
julia --project=. examples/atomic.jl
```

<<< ../../../../shared/elph/atomic.jl

## Check the total energy {#getting_started-3}

Set $\hbar=k_B=1$. The oscillator Hamiltonian is $\omega b^\dagger b$ with zero-point energy omitted. Root FCI gives the electronic energy, the scalar bath supplies the displacement shift and `free_phonon_thermo` restores the free oscillator baseline. At $\beta=1.8$ the total internal energies are −0.5275002705 and −1.0775002705.

The `hubbard_holstein_model` helper omits modes at `g=0`. To retain free oscillator thermodynamics, supply an explicit `PhononMode` with a zero coupling matrix.
