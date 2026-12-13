"""
    free_phonon_thermo(modes, beta) -> NamedTuple

Exact thermodynamic baseline of the decoupled harmonic phonon bath
`sum_alpha omega_alpha * b_alpha^dag b_alpha` (without zero-point shift, matching `FeynmanVernonBath`):
- `logZ`: `sum_alpha -log(1 - exp(-beta * omega_alpha))`
- `free_energy`: `-logZ / beta`
- `energy`: `sum_alpha omega_alpha / (exp(beta * omega_alpha) - 1)`
"""
function free_phonon_thermo(modes::AbstractVector{PhononMode}, beta::Real)
    bf = Float64(beta)
    isfinite(bf) && bf > 0.0 || throw(ArgumentError("beta must be finite and > 0"))
    logZ = 0.0
    energy = 0.0
    for mode in modes
        x = bf * mode.omega
        if x < floatmin(Float64)
            # The product may underflow while log(beta*omega) is still finite.
            logZ -= log(bf) + log(mode.omega)
            energy += inv(bf)
        elseif x <= log(2.0)
            logZ -= log(-expm1(-x))
            energy += mode.omega / expm1(x)
        else
            logZ -= log1p(-exp(-x))
            energy += x < 700 ? mode.omega / expm1(x) : exp(log(mode.omega) - x)
        end
    end
    free_energy = -logZ / bf
    entropy = logZ + bf * energy
    return (; logZ, free_energy, energy, entropy)
end
