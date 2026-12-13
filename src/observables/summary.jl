function _summarize_elph_batch(
    batch,
    modes::Vector{PhononMode},
    M::Int,
    n_up::Int,
    n_dn::Int,
    beta::Float64,
    pair_form_factors,
)
    h = batch.h
    off_lo = maximum(batch.l_lo)
    off_hi = maximum(batch.l_hi)
    w_lo = Opath.Core.lrfep_scaled_values(batch.l_lo, batch.s_lo, off_lo)
    w_hi = Opath.Core.lrfep_scaled_values(batch.l_hi, batch.s_hi, off_hi)

    u_fn(x, y) = (x > 0 && y > 0) ? ((log(x) - log(y)) + (off_lo - off_hi)) / (2 * h) : NaN
    f_fn(x, y) = (x > 0 && y > 0) ? -0.5 * ((log(x) + off_lo) + (log(y) + off_hi)) / beta : NaN

    ess, max_w_frac = Opath.Core.lrfep_ess_and_maxfrac(w_lo)
    jc_u = Opath.Core.lrfep_block_jackknife(u_fn, max_w_frac, ess, w_lo, w_hi)
    jc_f = Opath.Core.lrfep_block_jackknife(f_fn, max_w_frac, ess, w_lo, w_hi)

    ph0 = free_phonon_thermo(modes, beta)
    energy_eff = jc_u.est
    free_energy_eff = jc_f.est
    energy = energy_eff + ph0.energy
    free_energy = free_energy_eff + ph0.free_energy
    logZ_eff = isfinite(free_energy_eff) ? -beta * free_energy_eff : NaN
    logZ = logZ_eff + ph0.logZ

    L = length(w_lo)
    avg_sign = mean(batch.s_lo)

    obs_summary = if batch.mids === nothing
        nothing
    else
        mids = batch.mids
        logs_m = Float64[m.logw for m in mids]
        signs_m = Float64[m.sgn for m in mids]
        off_m = maximum(logs_m)
        w_m = Opath.Core.lrfep_scaled_values(logs_m, signs_m, off_m)
        abs_w_m = Float64[iszero(w_m[i]) ? 0.0 : exp(logs_m[i] - off_m) for i in 1:L]

        sp_num = Float64[abs_w_m[i] * mids[i].S_pair_num for i in 1:L]
        cdw_num = Float64[abs_w_m[i] * mids[i].S_cdw_num for i in 1:L]
        ratio_fn(num, den) = den > 0 ? num / den : NaN
        jc_sp = Opath.Core.lrfep_block_jackknife(ratio_fn, max_w_frac, ess, sp_num, w_m)
        jc_cdw = Opath.Core.lrfep_block_jackknife(ratio_fn, max_w_frac, ess, cdw_num, w_m)

        sum_w = sum(w_m)
        P_pair_matrix = sum(abs_w_m[i] .* mids[i].P_pair_num for i in 1:L) ./ sum_w
        density = sum(abs_w_m[i] .* mids[i].density_num for i in 1:L) ./ sum_w

        n_ff = pair_form_factors === nothing ? 0 : length(pair_form_factors)
        ff_pair = Float64[]
        ff_pair_se = Float64[]
        for k in 1:n_ff
            fk_num = Float64[abs_w_m[i] * mids[i].ff_num[k] for i in 1:L]
            jc_fk = Opath.Core.lrfep_block_jackknife(ratio_fn, max_w_frac, ess, fk_num, w_m)
            push!(ff_pair, jc_fk.est)
            push!(ff_pair_se, jc_fk.se)
        end
        spin_gap_J = NaN; spin_gap_se = NaN
        if mids[1].has_spin
            w_S0 = Float64[m.w_S0 * exp(m.off - off_m) for m in mids]
            w_T1 = Float64[m.w_T1 * exp(m.off - off_m) for m in mids]
            j_fn(s0, t1) = (s0 > 0 && t1 > 0) ? -log(t1 / s0) / beta : NaN
            jc_J = Opath.Core.lrfep_block_jackknife(j_fn, max_w_frac, ess, w_S0, w_T1)
            spin_gap_J = jc_J.est
            spin_gap_se = jc_J.se
        end

        pair_binding_energy = NaN; pair_binding_se = NaN
        if mids[1].can_bind
            mean_ln = mean(m.ln_mid for m in mids)
            wp0 = Float64[m.w_p0 * exp(m.off - off_m) for m in mids]
            wp1 = Float64[m.w_p1 * exp(m.off - off_m + (m.ln_mid - mean_ln)) for m in mids]
            wp2 = Float64[m.w_p2 * exp(m.off - off_m + 2.0 * (m.ln_mid - mean_ln)) for m in mids]
            # Delta_pair = 2 F_{n+1,n} - F_{n+1,n+1} - F_{n,n} = (1/beta) log(Z_{n+1,n+1} * Z_{n,n} / Z_{n+1,n}^2)
            bind_fn(z0, z1, z2) = (z0 > 0 && z1 > 0 && z2 > 0) ? log((z0 * z2) / (z1 * z1)) / beta : NaN
            jc_b = Opath.Core.lrfep_block_jackknife(bind_fn, max_w_frac, ess, wp0, wp1, wp2)
            pair_binding_energy = jc_b.est
            pair_binding_se = jc_b.se
        end

        (;
            S_pair=jc_sp.est,
            S_pair_se=jc_sp.se,
            S_cdw=jc_cdw.est,
            S_cdw_se=jc_cdw.se,
            P_pair_matrix,
            density,
            form_factor_pair=ff_pair,
            form_factor_pair_se=ff_pair_se,
            spin_gap_J,
            spin_gap_se,
            pair_binding_energy,
            pair_binding_se,
            avg_sign_mid=mean(signs_m),
        )
    end

    return (;
        energy,
        energy_se=jc_u.se,
        free_energy,
        free_energy_se=jc_f.se,
        logZ,
        energy_eff,
        free_energy_eff,
        logZ_eff,
        phonon_baseline=ph0,
        avg_sign=avg_sign,
        ess,
        max_w_frac,
        w_lo,
        w_hi,
        off_lo,
        off_hi,
        observables=obs_summary,
    )
end
