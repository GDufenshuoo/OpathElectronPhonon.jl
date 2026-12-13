# Retarded fields and fixed spin counts {#guide-fields-1}

Each phonon mode has a positive frequency $\omega_a$ and a real symmetric matrix $G^a$. Both spin species see the same coupling.

$$
H=H_{\rm el}+\sum_a\left[\omega_a b_a^\dagger b_a+
(b_a+b_a^\dagger)\sum_{ij\sigma}G^a_{ij}c^\dagger_{i\sigma}c_{j\sigma}\right].
$$

For time step $\Delta\tau=\beta/P$, transform independent standard normal draws $\eta$ into $\phi=L\eta$. Every row of the covariance $LL^\mathsf T$ sums to $2\Delta\tau/\omega$. Drawing the fields independently on each slice would lose the correlations between slices.

<<< ../../../../../shared/elph/retardation.jl

## Extracting a canonical trace {#guide-fields-2}

For a single-particle propagator $B$, the coefficient of $z^n$ in $\det(I+zB)$ is the trace for $n$ electrons of one spin. Multiply the two spin coefficients for the electronic path trace. `canonical_one_rdm` also returns a one-body density matrix with trace $n$.

`centering=:hartree` uses a fixed-number mean-field estimate for the shift. `:uniform` uses uniform occupations and `:none` leaves the field unshifted. Compare energies, uncertainties and effective sample sizes across settings. Coulomb fields can produce negative electronic trace contributions.
