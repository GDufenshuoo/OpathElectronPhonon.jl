# Multiband pair correlations {#guide-multiband-1}

Orbitals one and two form the first band. Orbitals three and four form the second. The first two phonons couple to the individual band densities and the third modulates interband hopping. Reverse the sign of the pair matrix on the second band to compare equal-sign and sign-changing channels.

<<< ../../../../../shared/elph/multiband.jl

## Comparing two channels {#guide-multiband-2}

Both matrices have unit Frobenius norm. The given seed yields equal-time correlations of about 0.371 and 0.318. Both estimates share paths, so preserve their covariance when estimating a difference. Equal-time correlations in a finite system alone cannot establish long-range order or a critical temperature.

## Neighboring sectors {#guide-multiband-3}

For equal spin counts between empty and full shells, `spin_gap_J` gives a finite-temperature free-energy difference from the ratio of one triplet component to the singlet partition function. `pair_binding_energy` combines three adjacent charge sectors. It requires `centering=:none`, equal up and down counts and room to add one electron of each spin. Unavailable diagnostics return `NaN`.
