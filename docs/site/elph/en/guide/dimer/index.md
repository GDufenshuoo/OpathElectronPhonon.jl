# Energy and pairing on two sites {#guide-dimer-1}

Place one electron of each spin on two sites. Use hopping $t=1$ as the energy unit and take $U=1.2$, $\omega=1.8$, $g=0.75$, $\beta=1.2$. Electrons now hop between sites, so the static displacement formula alone cannot give the thermal trace.

<<< ../../../../../shared/elph/dimer.jl

## Two time grids {#guide-dimer-2}

`run_elph_lrfep` uses a fixed `P`. `solve_superconducting_lrfep` builds paths on $P$ and $2P$ slices from common random draws. If the leading discretization error scales as $\Delta\tau^2$, then $(4U_{2P}-U_P)/3$ cancels that term. Free energy uses the same extrapolation. Set `use_richardson=false` for the fine-grid estimate.

Pair and charge correlations use the fine grid. `trotter_err_est` is a heuristic based on the difference between grids. Double the grid again to check whether the calculation is in the quadratic convergence regime.

## Correlations {#guide-dimer-3}

Let $\Delta_i=c_{i\downarrow}c_{i\uparrow}$. `S_pair` sums all entries of $\langle\Delta_i^\dagger\Delta_j\rangle$ and divides by the orbital count. `S_cdw` alternates the signs of density correlations. The normalized s-wave form factor here reproduces `S_pair`. See the [truncated diagonalization comparison](../../reference/validation/).
