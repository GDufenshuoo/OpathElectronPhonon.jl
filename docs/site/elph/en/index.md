# Electrons and phonons {#elph-1}

An electron displaces a local oscillator. Two electrons on the same site double the displacement and quadruple the energy lowering. This quadratic dependence lets a phonon-mediated attraction offset part of the Coulomb repulsion.

<PolaronFigure />

## Three packages in one calculation {#elph-2}

Opath.jl provides low-rank electron interactions and fixed-number traces. FeynmanVernonBath.jl integrates the periodic covariance over time slices. OpathElectronPhonon.jl combines both ingredients to sample electronic propagators and estimate energies and correlations.

Start with the [one-site solution](getting_started/) and follow the [retarded field](guide/fields/) into the propagator. With hopping, compare [pairing on two sites](guide/dimer/) and [pair channels in a multiband model](guide/multiband/).

[Numerical checks](reference/validation/) · [API reference](reference/api/)
