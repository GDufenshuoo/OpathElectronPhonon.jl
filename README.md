# OpathElectronPhonon.jl

[![CI](https://github.com/GDufenshuoo/OpathElectronPhonon.jl/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/GDufenshuoo/OpathElectronPhonon.jl/actions/workflows/ci.yml)
[![Julia 1.10+](https://img.shields.io/badge/Julia-1.10%2B-9558B2)](https://julialang.org/downloads/)
[![Documentation](https://img.shields.io/badge/docs-online-2563eb)](https://blog.zilongwang.site/Opath-docs/elph/en/)

OpathElectronPhonon combines low-rank electronic interactions from [Opath.jl](https://github.com/GDufenshuoo/Opath.jl)
with retarded oscillator fields from [FeynmanVernonBath.jl](https://github.com/GDufenshuoo/FeynmanVernonBath.jl).
It estimates energies, free energies, pairing and density correlations at fixed spin populations.

[API reference](https://blog.zilongwang.site/Opath-docs/elph/en/reference/api/) · [Examples](examples/) · [Contributing](CONTRIBUTING.md)

## Installation

Use Julia 1.10 or later in the 1.x series. Install the unregistered packages together so Julia can resolve their dependencies.
Run the following in a Julia REPL with your project environment active.

```julia
using Pkg
Pkg.add([
    Pkg.PackageSpec(url="https://github.com/GDufenshuoo/Opath.jl.git"),
    Pkg.PackageSpec(url="https://github.com/GDufenshuoo/FeynmanVernonBath.jl.git"),
    Pkg.PackageSpec(url="https://github.com/GDufenshuoo/OpathElectronPhonon.jl.git"),
])
```

## Quick start

Compute the energy shift of one electron coupled to a single oscillator.

```julia
using Opath, OpathElectronPhonon

omega, g, beta = 1.4, 0.7, 1.8
h = ISDFHamiltonian(fill(-0.3, 1, 1), [0.8], [ones(1, 1)])
model = ElectronPhononModel(h, [PhononMode(omega, fill(g, 1, 1))])
free = free_phonon_thermo(model.modes, beta)
result = run_elph_lrfep(model, 1, 0, beta;
    P=8, n_paths=64, centering=:hartree, seed=101)
shift = result.energy - free.energy - (-0.3)
@assert isapprox(shift, -g^2 / omega; atol=1e-10)
@show shift result.energy result.free_energy
```

The displacement lowers the energy by 0.35. The total includes all listed free oscillators
and omits their zero-point energies.

## Examples

- [Atomic limit](examples/atomic.jl) checks one and two electrons against the scalar bath and electronic FCI.
- [Retardation](examples/retardation.jl) checks the integrated covariance.
- [Dimer](examples/dimer.jl) estimates the energy and pairing on two sites.
- [Multiband model](examples/multiband.jl) resolves pairing by form factor.

Check the average sign, effective sample size and time-step dependence before interpreting
correlations. Finite-system pairing alone cannot determine a critical temperature.

## Development

Clone the repositories you need into a common parent directory. Reuse any existing checkouts.

```sh
git clone https://github.com/GDufenshuoo/Opath.jl.git
git clone https://github.com/GDufenshuoo/FeynmanVernonBath.jl.git
git clone https://github.com/GDufenshuoo/OpathElectronPhonon.jl.git
cd OpathElectronPhonon.jl
julia --project=. scripts/setup.jl
julia --project=. -e 'using Pkg; Pkg.test()'
```

See [CONTRIBUTING.md](CONTRIBUTING.md) for fast tests and the documentation build.

## Citation and license

If you use OpathElectronPhonon.jl in your research, please [cite the software](CITATION.cff).

Copyright © 2026 Zilong Wang. Released under the [MIT License](LICENSE).
