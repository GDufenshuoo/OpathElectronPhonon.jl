"""
    RetardedPhononKernel

Lower-triangular covariance factors `L[a]` (`P x P`) of the retarded
Feynman–Vernon circulant covariance matrix
`Sigma_a[s, t] = dtau^2 * phonon_cell_averaged_kernel(omega_a, beta, P)[mod(s - t, P) + 1]`.
Because `(beta / P) * sum(kbar) == 2 / omega_a`, sampling `phi_a = L[a] * eta_a`
with `eta_a ~ N(0, I_P)` reproduces `E[exp(sum_s phi_a[s] O_a[s])] = exp(S_FV[O_a])`
for the integrated cell fields.
"""
struct RetardedPhononKernel
    beta::Float64
    P::Int
    dtau::Float64
    cholesky_L::Vector{Matrix{Float64}}
    row_sums::Vector{Float64}
end

function RetardedPhononKernel(modes::AbstractVector{PhononMode}, beta::Real, P::Int)
    bf = Float64(beta)
    isfinite(bf) && bf > 0.0 || throw(ArgumentError("beta must be finite and > 0"))
    P >= 1 || throw(ArgumentError("P must be >= 1"))
    dtau = bf / Float64(P)
    cholesky_L = Vector{Matrix{Float64}}(undef, length(modes))
    row_sums = Vector{Float64}(undef, length(modes))

    for (idx, mode) in enumerate(modes)
        cholesky_L[idx] = phonon_cell_covariance_factor(mode.omega, bf, P)
        row_sums[idx] = (2.0 * dtau) / mode.omega
    end
    return RetardedPhononKernel(bf, P, dtau, cholesky_L, row_sums)
end
