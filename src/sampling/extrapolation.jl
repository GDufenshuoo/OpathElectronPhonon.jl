# Joint jackknife retains the covariance between the two time grids.
function _paired_summary(fine_sum, s_cl, l_cl, s_ch, l_ch, h, bf,
    P_coarse, P_fine, use_richardson)
    off_cl = maximum(l_cl); off_ch = maximum(l_ch)
    off_fl = fine_sum.off_lo; off_fh = fine_sum.off_hi
    w_cl = Opath.Core.lrfep_scaled_values(l_cl, s_cl, off_cl)
    w_ch = Opath.Core.lrfep_scaled_values(l_ch, s_ch, off_ch)
    w_fl = fine_sum.w_lo
    w_fh = fine_sum.w_hi

    u_c_fn(x, y) = (x > 0 && y > 0) ? ((log(x) - log(y)) + (off_cl - off_ch)) / (2 * h) : NaN
    u_f_fn(x, y) = (x > 0 && y > 0) ? ((log(x) - log(y)) + (off_fl - off_fh)) / (2 * h) : NaN
    f_c_fn(x, y) = (x > 0 && y > 0) ? -0.5 * ((log(x) + off_cl) + (log(y) + off_ch)) / bf : NaN
    f_f_fn(x, y) = (x > 0 && y > 0) ? -0.5 * ((log(x) + off_fl) + (log(y) + off_fh)) / bf : NaN
    u_rich_fn(xc, yc, xf, yf) = (4 * u_f_fn(xf, yf) - u_c_fn(xc, yc)) / 3
    f_rich_fn(xc, yc, xf, yf) = (4 * f_f_fn(xf, yf) - f_c_fn(xc, yc)) / 3
    dU_fn(xc, yc, xf, yf) = u_f_fn(xf, yf) - u_c_fn(xc, yc)

    ess = fine_sum.ess
    max_w_frac = fine_sum.max_w_frac
    jc_uc = Opath.Core.lrfep_block_jackknife(u_c_fn, max_w_frac, ess, w_cl, w_ch)
    jc_ur = Opath.Core.lrfep_block_jackknife(u_rich_fn, max_w_frac, ess, w_cl, w_ch, w_fl, w_fh)
    jc_fr = Opath.Core.lrfep_block_jackknife(f_rich_fn, max_w_frac, ess, w_cl, w_ch, w_fl, w_fh)
    jc_dt = Opath.Core.lrfep_block_jackknife(dU_fn, max_w_frac, ess, w_cl, w_ch, w_fl, w_fh)

    ph0 = fine_sum.phonon_baseline
    u_coarse = jc_uc.est + ph0.energy
    u_fine = fine_sum.energy
    u_rich = jc_ur.est + ph0.energy
    f_rich = jc_fr.est + ph0.free_energy

    dU_trot = jc_dt.est
    se_trot = jc_dt.se
    trotter_err = use_richardson ? (abs(dU_trot) + 0.5 * se_trot) / 12.0 : (abs(dU_trot) + 0.5 * se_trot) / 3.0

    energy = use_richardson ? u_rich : u_fine
    energy_se = use_richardson ? jc_ur.se : fine_sum.energy_se
    free_energy = use_richardson ? f_rich : fine_sum.free_energy
    free_energy_se = use_richardson ? jc_fr.se : fine_sum.free_energy_se
    logZ_eff = -bf * (free_energy - ph0.free_energy)
    logZ = logZ_eff + ph0.logZ

    return (;
        energy,
        energy_se,
        free_energy,
        free_energy_se,
        logZ,
        u_coarse,
        u_fine,
        u_rich,
        dU_trot,
        se_trot,
        trotter_err_est=trotter_err,
        P_coarse,
        P_fine,
        avg_sign=fine_sum.avg_sign,
        ess,
        max_w_frac,
        phonon_baseline=ph0,
        observables=fine_sum.observables,
    )
end
