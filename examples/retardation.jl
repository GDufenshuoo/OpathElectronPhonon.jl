using FeynmanVernonBath, OpathElectronPhonon, LinearAlgebra

beta, P = 2.0, 8
modes = [PhononMode(1.5, [0.3 0.0; 0.0 0.3]),
         PhononMode(2.2, [0.0 0.2; 0.2 0.0])]
fields = RetardedPhononKernel(modes, beta, P)
for (a, mode) in enumerate(modes)
    row = phonon_cell_averaged_kernel(mode.omega, beta, P)
    L = fields.cholesky_L[a]
    @assert L * L' ≈ [(beta/P)^2 * row[mod(i-j, P)+1] for i in 1:P, j in 1:P]
    @show mode.omega fields.row_sums[a]
end
