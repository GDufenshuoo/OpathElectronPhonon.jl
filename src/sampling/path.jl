function _elph_single_grid_path!(
    scr,
    cmodel::_CenteredElPhModel,
    modes::Vector{PhononMode},
    kern_lo::RetardedPhononKernel,
    kern_hi::RetardedPhononKernel,
    kern_mid::Union{Nothing,RetardedPhononKernel},
    P::Int,
    n_up::Int,
    n_dn::Int,
    N::Int,
    n_cols::Int,
    n_partial::Int,
    n_full::Int,
    up_rem::Int,
    dn_rem::Int,
    times::Tuple{Float64,Float64},
    beta_mid::Float64,
    hr::Tuple{Float64,Float64},
    hr_mid::Float64,
    H_mats::Tuple{Matrix{Float64},Matrix{Float64}},
    H_mid::Union{Nothing,Matrix{Float64}},
    S_mats,
    S_mid,
    full_coeffs,
    mode_traces::Vector{Float64},
    energy_ref::Float64,
    measure_obs::Bool,
    pair_form_factors,
    rng::Random.AbstractRNG,
)
    centered = cmodel.el_centered
    fac = centered.factor
    has_el_shift = centered.has_scalar_shift
    has_ph_shift = cmodel.has_phonon_shift
    o_bar = cmodel.o_bar
    n_modes = length(modes)

    # Sample electronic standard normals and correlated retarded phonon paths.
    isempty(scr.xi_p) || randn!(rng, scr.xi_p)
    isempty(scr.xi_n) || randn!(rng, scr.xi_n)
    @inbounds for a in 1:n_modes
        randn!(rng, scr.eta)
        mul!(view(scr.phi_lo, :, a), kern_lo.cholesky_L[a], scr.eta)
        mul!(view(scr.phi_hi, :, a), kern_hi.cholesky_L[a], scr.eta)
        if measure_obs && kern_mid !== nothing
            mul!(view(scr.phi_mid, :, a), kern_mid.cholesky_L[a], scr.eta)
        end
    end

    fill!(scr.V_lo, 0); fill!(scr.V_hi, 0)
    @inbounds for i in 1:n_cols
        scr.V_lo[i, i] = 1
        scr.V_hi[i, i] = 1
    end
    need_V_mid_for_bind = (n_partial == 0 && measure_obs && n_up == n_dn && n_up < fac.M && cmodel.centering_mode === :none)
    if measure_obs
        fill!(scr.V_mid, 0)
        if !isempty(scr.V_mid)
            @inbounds for i in 1:n_cols
                scr.V_mid[i, i] = 1
            end
        end
    end

    ln_lo = 0.0; ln_hi = 0.0; ln_mid = 0.0
    fp = 0.0; fn = 0.0; sc_p = 0.0; sc_n = 0.0
    ph_sc_lo = 0.0; ph_sc_hi = 0.0; ph_sc_mid = 0.0
    ph_full_lo = 0.0; ph_full_hi = 0.0; ph_full_mid = 0.0

    for s in 1:P
        (N == 0 && !need_V_mid_for_bind) && break
        xp = view(scr.xi_p, :, s)
        xn = view(scr.xi_n, :, s)
        Opath.Core.lrfep_field!(scr.Yp, fac.B_pos, xp)
        Opath.Core.lrfep_field!(scr.Yn, fac.B_neg, xn)
        if has_el_shift
            sc_p += dot(centered.s_pos, xp)
            sc_n += dot(centered.s_neg, xn)
        end
        if full_coeffs !== nothing
            fp += dot(full_coeffs, scr.Yp)
            fn += dot(full_coeffs, scr.Yn)
        end
        if has_ph_shift
            @inbounds for a in 1:n_modes
                oa = o_bar[a]
                ph_sc_lo += oa * scr.phi_lo[s, a]
                ph_sc_hi += oa * scr.phi_hi[s, a]
                if measure_obs
                    ph_sc_mid += oa * scr.phi_mid[s, a]
                end
            end
        end
        if n_full > 0
            @inbounds for a in 1:n_modes
                tr_a = mode_traces[a]
                ph_full_lo += scr.phi_lo[s, a] * tr_a
                ph_full_hi += scr.phi_hi[s, a] * tr_a
                if measure_obs
                    ph_full_mid += scr.phi_mid[s, a] * tr_a
                end
            end
        end
        if n_partial > 0
            _apply_elph_slice!(scr.V_lo, H_mats[1], centered, modes, scr.Yp, scr.Yn,
                view(scr.phi_lo, s, :), hr[1], S_mats[1], scr.ws)
            ln_lo += Opath.Core.lrfep_rescale!(scr.V_lo)
            _apply_elph_slice!(scr.V_hi, H_mats[2], centered, modes, scr.Yp, scr.Yn,
                view(scr.phi_hi, s, :), hr[2], S_mats[2], scr.ws)
            ln_hi += Opath.Core.lrfep_rescale!(scr.V_hi)
        end
        if measure_obs && H_mid !== nothing && (n_partial > 0 || need_V_mid_for_bind)
            _apply_elph_slice!(scr.V_mid, H_mid, centered, modes, scr.Yp, scr.Yn,
                view(scr.phi_mid, s, :), hr_mid, S_mid, scr.ws)
            ln_mid += Opath.Core.lrfep_rescale!(scr.V_mid)
        end
    end

    c_lo = Opath.Core.lrfep_record_path_endpoint!(
        scr, scr.V_lo, ln_lo, times[1], energy_ref, N, n_partial, n_full, up_rem, dn_rem,
        fp, fn, sc_p, sc_n, 2 * hr[1],
    )
    c_hi = Opath.Core.lrfep_record_path_endpoint!(
        scr, scr.V_hi, ln_hi, times[2], energy_ref, N, n_partial, n_full, up_rem, dn_rem,
        fp, fn, sc_p, sc_n, 2 * hr[2],
    )
    g_lo = (c_lo[1], c_lo[2] - ph_sc_lo + n_full * ph_full_lo)
    g_hi = (c_hi[1], c_hi[2] - ph_sc_hi + n_full * ph_full_hi)

    if !measure_obs
        return g_lo, g_hi, nothing
    end

    mid_data = _eval_mid_observables(
        scr.V_mid, fac.M, n_partial, n_full, up_rem, dn_rem, n_up, n_dn,
        ln_mid, beta_mid, energy_ref, hr_mid, fn, fp, sc_n, sc_p,
        ph_full_mid, ph_sc_mid, cmodel.centering_mode, pair_form_factors,
    )
    return g_lo, g_hi, mid_data
end
