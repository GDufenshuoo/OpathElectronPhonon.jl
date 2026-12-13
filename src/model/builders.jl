"""
    hubbard_holstein_model(M; t=1.0, U=0.0, omega=1.0, g=0.5, eps0=0.0, periodic=true) -> ElectronPhononModel

Construct a 1D `M`-site Hubbard–Holstein model with nearest-neighbor hopping `t`,
on-site Hubbard repulsion `U * sum_i n_{i,up} n_{i,dn}` (exact rank-1 ISDF),
and local Holstein phonons of frequency `omega` and coupling `g` on every site.
For `g=0` this helper returns only the electronic sector. To include free
oscillators, pass explicit zero-coupling modes to `ElectronPhononModel`.
"""
function hubbard_holstein_model(
    M::Int;
    t::Real=1.0,
    U::Real=0.0,
    omega::Real=1.0,
    g::Real=0.5,
    eps0::Real=0.0,
    periodic::Bool=true,
)
    M >= 1 || throw(ArgumentError("M must be >= 1"))
    tf = Float64(t)
    Uf = Float64(U)
    wf = Float64(omega)
    gf = Float64(g)
    ef = Float64(eps0)
    all(isfinite, (tf, Uf, wf, gf, ef)) || throw(ArgumentError("model parameters must be finite"))
    wf > 0.0 || throw(ArgumentError("phonon frequency omega must be > 0"))

    H1 = zeros(Float64, M, M)
    for i in 1:M
        H1[i, i] = ef
    end
    for i in 1:(M - 1)
        H1[i, i + 1] = H1[i + 1, i] = -tf
    end
    if periodic && M >= 3
        H1[1, M] = H1[M, 1] = -tf
    end

    lambdas = Float64[]
    L_ops = Matrix{Float64}[]
    if !iszero(Uf)
        for i in 1:M
            L_i = zeros(Float64, M, M)
            L_i[i, i] = 1.0
            push!(lambdas, Uf)
            push!(L_ops, L_i)
        end
    end
    ham = Opath.ISDFHamiltonian(M, H1, lambdas, L_ops, 0.0, collect(1:length(lambdas)), 0.0, length(lambdas))

    modes = PhononMode[]
    if !iszero(gf)
        for i in 1:M
            G_i = zeros(Float64, M, M)
            G_i[i, i] = gf
            push!(modes, PhononMode(wf, G_i))
        end
    end
    return ElectronPhononModel(ham, modes)
end

"""
    multiband_superconductor_model(H1, U_intra, omega_modes, G_modes; V_inter=nothing, E_nn=0.0)

Build a multi-band / Wannier effective superconducting electron–phonon model with:
- single-particle band Hamiltonian `H1` (`M x M` symmetric),
- intra-orbital Hubbard interactions `U_intra[i] * n_{i,up} n_{i,dn}`,
- optional symmetric density–density matrix `V_inter` (`0.5 * sum_{i != j} V_inter[i, j] n_i n_j`),
- arbitrary spin-symmetric phonon modes `(omega_modes[a], G_modes[a])` (from DFT/DFPT/EPW).
"""
function multiband_superconductor_model(
    H1::AbstractMatrix{<:Real},
    U_intra::AbstractVector{<:Real},
    omega_modes::AbstractVector{<:Real},
    G_modes::AbstractVector{<:AbstractMatrix{<:Real}};
    V_inter::Union{Nothing,AbstractMatrix{<:Real}}=nothing,
    E_nn::Real=0.0,
)
    M1, M2 = size(H1)
    M1 == M2 && M1 >= 1 || throw(DimensionMismatch("H1 must be nonempty and square"))
    length(U_intra) == M1 || throw(DimensionMismatch("U_intra length must match orbital count $M1"))
    length(omega_modes) == length(G_modes) ||
        throw(DimensionMismatch("omega_modes and G_modes must have equal length"))

    H1_sym = _symmetric_input(H1, "H1")
    lambdas = Float64[]
    L_ops = Matrix{Float64}[]
    for i in 1:M1
        ui = Float64(U_intra[i])
        isfinite(ui) || throw(ArgumentError("U_intra must be finite"))
        iszero(ui) && continue
        L_i = zeros(Float64, M1, M1)
        L_i[i, i] = 1.0
        push!(lambdas, ui)
        push!(L_ops, L_i)
    end
    if V_inter !== nothing
        size(V_inter) == (M1, M1) || throw(DimensionMismatch("V_inter must be $M1 x $M1"))
        V_sym = _symmetric_input(V_inter, "V_inter")
        # Remove diagonal (already handled by U_intra) before spectral decomposition.
        for i in 1:M1
            V_sym[i, i] = 0.0
        end
        eigV = eigen(Symmetric(V_sym))
        maxV = isempty(eigV.values) ? 0.0 : maximum(abs, eigV.values)
        for (val, vec) in zip(eigV.values, eachcol(eigV.vectors))
            abs(val) <= 1.0e-12 * maxV && continue
            push!(lambdas, val)
            push!(L_ops, diagm(0 => vec))
        end
    end
    ham = Opath.ISDFHamiltonian(
        M1, H1_sym, lambdas, L_ops, Float64(E_nn),
        collect(1:length(lambdas)), 0.0, length(lambdas),
    )
    modes = PhononMode[PhononMode(omega_modes[a], G_modes[a]) for a in eachindex(omega_modes)]
    return ElectronPhononModel(ham, modes)
end
