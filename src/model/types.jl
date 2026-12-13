# Reject nonsymmetric inputs before constructing rank-one channels.
function _symmetric_input(A, name)
    matrix = Matrix{Float64}(A)
    all(isfinite, matrix) || throw(ArgumentError("$name must be finite in Float64"))
    isapprox(matrix, transpose(matrix); rtol=1e-10, atol=1e-12) ||
        throw(ArgumentError("$name must be symmetric"))
    return 0.5 .* matrix .+ 0.5 .* transpose(matrix)
end

"""
    PhononMode(omega, coupling; tol=1e-12)

Single harmonic optical/lattice phonon mode of frequency `omega > 0` coupled to
the spin-symmetric electronic bilinear `sum_{p,q,sigma} coupling[p, q] * c_{p,sigma}^dag c_{q,sigma}`
via `gamma_alpha(R) = sum_{p,q,sigma} G_{pq} c_{p,sigma}^dag c_{q,sigma}`.
The coupling matrix is pre-decomposed into rank-one real spatial channels
`coupling = pivots * Diagonal(weights) * pivots'`.
"""
struct PhononMode
    omega::Float64
    coupling::Matrix{Float64}
    pivots::Matrix{Float64}
    weights::Vector{Float64}

    function PhononMode(omega::Real, coupling::AbstractMatrix{<:Real}; tol::Real=1.0e-12)
        wf = Float64(omega)
        isfinite(wf) && wf > 0.0 || throw(ArgumentError("phonon frequency omega must be finite and > 0"))
        M1, M2 = size(coupling)
        M1 == M2 && M1 >= 1 || throw(DimensionMismatch("phonon coupling matrix must be nonempty and square"))
        all(isfinite, coupling) || throw(ArgumentError("phonon coupling matrix must be finite"))
        tol_f = Float64(tol)
        isfinite(tol_f) && tol_f >= 0.0 || throw(ArgumentError("tol must be finite and >= 0"))
        G = _symmetric_input(coupling, "phonon coupling")
        eig = eigen(Symmetric(G))
        max_abs = isempty(eig.values) ? 0.0 : maximum(abs, eig.values)
        if max_abs <= 0.0
            return new(wf, G, zeros(Float64, M1, 0), Float64[])
        end
        kept = findall(v -> abs(v) > tol_f * max_abs, eig.values)
        return new(wf, G, eig.vectors[:, kept], eig.values[kept])
    end
end

"""
    ElectronPhononModel(el_factor::OrbitalLRFEPFactor, modes::Vector{PhononMode})
    ElectronPhononModel(ham::ISDFHamiltonian, modes::Vector{PhononMode}; tol=1e-12)
    ElectronPhononModel(H1::AbstractMatrix, modes::Vector{PhononMode}; E_nn=0.0)

Combined electronic + multi-mode retarded phonon Hamiltonian:
`H = H_el(el_factor) + sum_alpha [omega_alpha * b_alpha^dag b_alpha + (b_alpha + b_alpha^dag) * sum_{p,q,s} G^(alpha)_{pq} c_{p,s}^dag c_{q,s}]`.
"""
struct ElectronPhononModel
    el_factor::Opath.Core.OrbitalLRFEPFactor
    modes::Vector{PhononMode}

    function ElectronPhononModel(el_factor::Opath.Core.OrbitalLRFEPFactor, modes::AbstractVector{PhononMode})
        M = el_factor.M
        for (idx, mode) in enumerate(modes)
            size(mode.coupling, 1) == M ||
                throw(DimensionMismatch("phonon mode $idx dimension $(size(mode.coupling, 1)) != orbital count $M"))
        end
        return new(el_factor, collect(PhononMode, modes))
    end
end

function ElectronPhononModel(ham::Opath.ISDFHamiltonian, modes::AbstractVector{PhononMode}; tol::Real=1.0e-12)
    return ElectronPhononModel(Opath.build_orbital_lrfep_factor(ham; tol), modes)
end

function ElectronPhononModel(H1::AbstractMatrix{<:Real}, modes::AbstractVector{PhononMode}; E_nn::Real=0.0)
    M1, M2 = size(H1)
    M1 == M2 && M1 >= 1 || throw(DimensionMismatch("H1 must be nonempty and square"))
    ham = Opath.ISDFHamiltonian(_symmetric_input(H1, "H1"), Float64[], Matrix{Float64}[]; E_nn)
    return ElectronPhononModel(Opath.build_orbital_lrfep_factor(ham), modes)
end
