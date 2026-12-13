@inline function _apply_phonon_rank1_half!(
    V::Matrix{ComplexF64},
    modes::Vector{PhononMode},
    phi_row::AbstractVector{Float64},
    tmp::Vector{ComplexF64},
    reverse_order::Bool,
)
    n_modes = length(modes)
    idx_modes = reverse_order ? (n_modes:-1:1) : (1:1:n_modes)
    @inbounds for a in idx_modes
        phi_a = phi_row[a]
        iszero(phi_a) && continue
        pm = modes[a]
        r = length(pm.weights)
        idx_r = reverse_order ? (r:-1:1) : (1:1:r)
        for k in idx_r
            alpha = 0.5 * phi_a * pm.weights[k]
            Opath.Core.apply_rank1_exponential!(V, view(pm.pivots, :, k), alpha, tmp)
        end
    end
    return V
end

function _apply_elph_slice!(
    V::Matrix{ComplexF64},
    H_real::Matrix{Float64},
    centered::Opath.Core.LRFEPCompactCentered,
    modes::Vector{PhononMode},
    Y_pos::Vector{Float64},
    Y_neg::Vector{Float64},
    phi_row::AbstractVector{Float64},
    half_root::Float64,
    shell,
    ws::Opath.Core.OrbitalLRFEPWorkspace,
)
    fac = centered.factor
    Opath.Core.lrfep_halfstep_real!(V, H_real, shell, ws)
    _apply_phonon_rank1_half!(V, modes, phi_row, ws.projection, false)
    @inbounds for mu in 1:fac.R_eff
        Opath.Core.apply_rank1_exp_fast!(
            V, fac.pivots, mu, centered.pivot_nrm2[mu], centered.pivot_inv_nrm2[mu],
            Y_neg[mu], Y_pos[mu], half_root,
        )
    end
    @inbounds for mu in fac.R_eff:-1:1
        Opath.Core.apply_rank1_exp_fast!(
            V, fac.pivots, mu, centered.pivot_nrm2[mu], centered.pivot_inv_nrm2[mu],
            Y_neg[mu], Y_pos[mu], half_root,
        )
    end
    _apply_phonon_rank1_half!(V, modes, phi_row, ws.projection, true)
    Opath.Core.lrfep_halfstep_real!(V, H_real, shell, ws)
    return V
end

function _make_elph_scratch(M::Int, n_cols::Int, R_eff::Int, k_pos::Int, k_neg::Int, P::Int, n_modes::Int)
    return (;
        V_lo=zeros(ComplexF64, M, n_cols),
        V_hi=zeros(ComplexF64, M, n_cols),
        V_mid=zeros(ComplexF64, M, n_cols),
        ws=Opath.Core.OrbitalLRFEPWorkspace(M, n_cols, R_eff),
        hess_A=Matrix{ComplexF64}(undef, n_cols, n_cols),
        hess_v=Vector{ComplexF64}(undef, n_cols),
        hess_w=Vector{ComplexF64}(undef, n_cols),
        hess_f=Matrix{ComplexF64}(undef, n_cols + 1, n_cols + 1),
        hess_e=Vector{ComplexF64}(undef, n_cols + 1),
        xi_p=zeros(Float64, k_pos, P),
        xi_n=zeros(Float64, k_neg, P),
        Yp=zeros(Float64, R_eff),
        Yn=zeros(Float64, R_eff),
        eta=zeros(Float64, P),
        phi_lo=zeros(Float64, P, n_modes),
        phi_hi=zeros(Float64, P, n_modes),
        phi_mid=zeros(Float64, P, n_modes),
    )
end
