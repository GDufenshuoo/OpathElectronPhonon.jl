function _eval_mid_observables(
    V_mid::Matrix{ComplexF64},
    M::Int,
    n_partial::Int,
    n_full::Int,
    up_rem::Int,
    dn_rem::Int,
    n_up::Int,
    n_dn::Int,
    ln_mid::Float64,
    beta_mid::Float64,
    energy_ref::Float64,
    hr_mid::Float64,
    fn::Float64,
    fp::Float64,
    sc_n::Float64,
    sc_p::Float64,
    ph_full_mid::Float64,
    ph_sc_mid::Float64,
    centering_mode::Symbol,
    pair_form_factors,
)
    # Full shells carry unit weight in det(U) via `full_phase_mid` and contribute I_M to G.
    obs = if n_partial == 0
        I_obs = Matrix{ComplexF64}(I, M, M)
        measure_path_observables(I_obs, n_up, n_dn; pair_form_factors)
    else
        measure_path_observables(V_mid, up_rem, dn_rem; pair_form_factors)
    end
    G_up_phys = n_up == M ? Matrix{ComplexF64}(I, M, M) : obs.G_up
    G_dn_phys = n_dn == M ? Matrix{ComplexF64}(I, M, M) : obs.G_dn
    if n_full > 0 && n_partial > 0
        # Recompute mixed full+partial observables cleanly when one spin is completely full.
        P_pair = G_up_phys .* G_dn_phys
        S_pair = sum(P_pair) / Float64(M)
        n_u = diag(G_up_phys); n_d = diag(G_dn_phys)
        density = n_u .+ n_d
        N_uu = n_up == M ? ones(ComplexF64, M, M) : _canonical_same_spin_nn(V_mid, up_rem, obs.e_up, obs.G_up)
        N_dd = n_dn == M ? ones(ComplexF64, M, M) : _canonical_same_spin_nn(V_mid, dn_rem, obs.e_dn, obs.G_dn)
        N_corr = N_uu .+ N_dd .+ (n_u .* transpose(n_d)) .+ (n_d .* transpose(n_u))
        S_cdw = sum((isodd(i - j) ? -N_corr[i, j] : N_corr[i, j]) for i in 1:M, j in 1:M) / Float64(M)
        ff_vals = if pair_form_factors === nothing
            ComplexF64[]
        else
            ComplexF64[
                let D = ComplexF64.(Delta)
                    sum(conj.(D) .* (G_up_phys * D * transpose(G_dn_phys)))
                end
                for Delta in pair_form_factors
            ]
        end
        obs = (;
            weight=obs.weight,
            e_up=obs.e_up,
            e_dn=obs.e_dn,
            G_up=G_up_phys,
            G_dn=G_dn_phys,
            density,
            P_pair,
            S_pair,
            N_corr,
            S_cdw,
            form_factor_pair=ff_vals,
        )
    end

    N = n_up + n_dn
    full_re_mid = n_full * 2.0 * hr_mid * fn - N * 2.0 * hr_mid * sc_n + n_full * ph_full_mid - ph_sc_mid
    full_im_mid = n_full * 2.0 * hr_mid * fp - N * 2.0 * hr_mid * sc_p
    off_mid = muladd(n_partial, ln_mid, -beta_mid * energy_ref) + full_re_mid
    full_phase_mid = cis(full_im_mid)

    # Exact complex weight = w_base * full_phase_mid (preserve phase before multiplying complex observables!)
    w_cplx = n_partial == 0 ? full_phase_mid : (obs.weight * full_phase_mid)
    w_mid = real(w_cplx)
    sgn_mid = w_mid == 0.0 ? 0.0 : sign(w_mid)
    log_mid = w_mid == 0.0 ? -Inf : (log(abs(w_mid)) + off_mid)
    # Unit-modulus-normalized complex weight w_cplx / abs(w_mid): when summed with exp(logw - off_m), gives Re(w_cplx * obs)!
    inv_abs_w = w_mid == 0.0 ? 0.0 : inv(abs(w_mid))
    w_unit_re = real(w_cplx * obs.S_pair) * inv_abs_w
    w_unit_cdw = real(w_cplx * obs.S_cdw) * inv_abs_w
    w_unit_P = real.(w_cplx .* obs.P_pair) .* inv_abs_w
    w_unit_n = real.(w_cplx .* obs.density) .* inv_abs_w
    w_unit_ff = real.(w_cplx .* obs.form_factor_pair) .* inv_abs_w

    has_spin = (up_rem == dn_rem && 0 < up_rem < M && n_full == 0)
    w_S0 = 0.0; w_T1 = 0.0
    if has_spin
        e_vec = Opath.Core.lrfep_hessenberg_elem_sym(V_mid)
        sw = Opath.Core.lrfep_spin_weights(e_vec, up_rem)
        w_S0 = real(sw.Z_S0 * full_phase_mid)
        w_T1 = real(sw.Z_T_mz1 * full_phase_mid)
    end

    can_bind = (n_up == n_dn && n_up < M && n_full == 0 && centering_mode === :none)
    w_p0 = 0.0; w_p1 = 0.0; w_p2 = 0.0
    if can_bind
        e_vec = Opath.Core.lrfep_hessenberg_elem_sym(V_mid)
        e0 = e_vec[n_up + 1]
        e1 = e_vec[n_up + 2]
        w_p0 = real(e0 * e0 * full_phase_mid)
        w_p1 = real(e1 * e0 * full_phase_mid)
        w_p2 = real(e1 * e1 * full_phase_mid)
    end

    return (;
        sgn=sgn_mid,
        logw=log_mid,
        off=off_mid,
        ln_mid,
        phase=full_phase_mid,
        S_pair_num=w_unit_re,
        S_cdw_num=w_unit_cdw,
        P_pair_num=w_unit_P,
        density_num=w_unit_n,
        ff_num=w_unit_ff,
        w_S0,
        w_T1,
        has_spin,
        w_p0,
        w_p1,
        w_p2,
        can_bind,
    )
end
