"""
    measure_path_observables(U, n_up, n_dn; pair_form_factors=nothing)

Evaluate exact fixed-field canonical observables inside the `(n_up, n_dn)` sector:
- `weight`: `e_{n_up}(U) * e_{n_dn}(U)`
- `P_pair`: `M x M` equal-time s-wave pair correlation matrix `P[i, j] = <c_{j,up}^dag c_{j,dn}^dag c_{i,dn} c_{i,up}>_U = G_up[i, j] * G_dn[i, j]`
- `S_pair`: s-wave pairing structure factor `(1 / M) * sum(P_pair)`
- `N_corr`: exact canonical `M x M` total density-density correlation `<n_i n_j>_U` (preserving `sum(N_corr) == (n_up + n_dn)^2` per path!)
- `S_cdw`: staggered density-density structure factor `(1 / M) * sum_{i,j} (-1)^(i-j) <n_i n_j>_U`
- `form_factor_pair`: vector of `<Delta_k^dag Delta_k>_U = Tr(Delta_k' * G_up * Delta_k * transpose(G_dn))`.
"""
function measure_path_observables(
    U::AbstractMatrix{<:Number},
    n_up::Int,
    n_dn::Int;
    pair_form_factors::Union{Nothing,AbstractVector{<:AbstractMatrix{<:Number}}}=nothing,
)
    M = size(U, 1)
    Uc = Matrix{ComplexF64}(U)
    r_up = canonical_one_rdm(Uc, n_up)
    r_dn = n_dn == n_up ? r_up : canonical_one_rdm(Uc, n_dn)
    G_up = r_up.G
    G_dn = r_dn.G

    P_pair = G_up .* G_dn
    S_pair = sum(P_pair) / Float64(M)

    n_up_diag = diag(G_up)
    n_dn_diag = diag(G_dn)
    density = n_up_diag .+ n_dn_diag

    N_uu = _canonical_same_spin_nn(Uc, n_up, r_up.e_n, G_up)
    N_dd = n_dn == n_up ? N_uu : _canonical_same_spin_nn(Uc, n_dn, r_dn.e_n, G_dn)
    N_corr = Matrix{ComplexF64}(undef, M, M)
    S_cdw = zero(ComplexF64)
    @inbounds for j in 1:M, i in 1:M
        val = N_uu[i, j] + N_dd[i, j] +
              n_up_diag[i] * n_dn_diag[j] +
              n_dn_diag[i] * n_up_diag[j]
        N_corr[i, j] = val
        S_cdw += (isodd(i - j) ? -val : val)
    end
    S_cdw /= Float64(M)

    ff_vals = if pair_form_factors === nothing
        ComplexF64[]
    else
        ComplexF64[
            let D = ComplexF64.(Delta)
                sum(conj.(D) .* (G_up * D * transpose(G_dn)))
            end
            for Delta in pair_form_factors
        ]
    end

    return (;
        weight=r_up.e_n * r_dn.e_n,
        e_up=r_up.e_n,
        e_dn=r_dn.e_n,
        G_up,
        G_dn,
        density,
        P_pair,
        S_pair,
        N_corr,
        S_cdw,
        form_factor_pair=ff_vals,
    )
end
