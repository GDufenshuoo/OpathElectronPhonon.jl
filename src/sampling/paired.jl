"""
    solve_superconducting_lrfep(model::ElectronPhononModel, n_up::Int, n_dn::Int, beta::Real;
                                P_coarse=12, n_paths=1024, use_richardson=true,
                                centering=:hartree, measure_observables=true,
                                pair_form_factors=nothing, seed=42)

Coupled `(P_coarse, 2 * P_coarse)` Brownian-tree + retarded-kernel Richardson
extrapolation solver for multi-band superconducting materials and Hubbard–Holstein models.
Extrapolate energy and free energy assuming a leading quadratic slice error.
Observables use the fine grid. Depending on the sector and centering, these include
canonical pairing correlations (`S_pair`, `form_factor_pair`), charge correlations (`S_cdw`),
spin gap (`spin_gap_J`), and pairing binding energy (`pair_binding_energy`).
"""
function solve_superconducting_lrfep(
    model::ElectronPhononModel,
    n_up::Int,
    n_dn::Int,
    beta::Real;
    P_coarse::Int=12,
    n_paths::Int=1024,
    use_richardson::Bool=true,
    centering::Symbol=:hartree,
    measure_observables::Bool=true,
    pair_form_factors=nothing,
    seed::Int=42,
)
    M, bf = _validate_run(model, n_up, n_dn, beta, n_paths, pair_form_factors)
    P_coarse >= 2 || throw(ArgumentError("P_coarse must be >= 2"))
    P_fine = Base.checked_mul(2, P_coarse)
    cmodel = _center_elph_model(model, n_up, n_dn, bf, centering)
    (; fac, N, n_full, up_rem, dn_rem, n_partial, n_cols, h, times, eig,
        full_coeffs, energy_ref) = _sector_setup(cmodel, n_up, n_dn, bf, measure_observables)
    tau_c = (times[1] / P_coarse, times[2] / P_coarse)
    tau_f = (times[1] / P_fine, times[2] / P_fine)
    tau_mid = bf / P_fine
    hr_c = (sqrt(tau_c[1]) / 2, sqrt(tau_c[2]) / 2)
    hr_f = (sqrt(tau_f[1]) / 2, sqrt(tau_f[2]) / 2)
    hr_mid = sqrt(tau_mid) / 2
    Hc = ntuple(j -> Opath.Core.lrfep_onebody_step_real(eig, tau_c[j]), 2)
    Hf = ntuple(j -> Opath.Core.lrfep_onebody_step_real(eig, tau_f[j]), 2)
    H_mid = measure_observables ? Opath.Core.lrfep_onebody_step_real(eig, tau_mid) : nothing
    Sc = ntuple(j -> Opath.Core.lrfep_shell_step(fac, tau_c[j]), 2)
    Sf = ntuple(j -> Opath.Core.lrfep_shell_step(fac, tau_f[j]), 2)
    S_mid = measure_observables ? Opath.Core.lrfep_shell_step(fac, tau_mid) : nothing

    k_lo_c = RetardedPhononKernel(model.modes, times[1], P_coarse)
    k_hi_c = RetardedPhononKernel(model.modes, times[2], P_coarse)
    k_lo_f = RetardedPhononKernel(model.modes, times[1], P_fine)
    k_hi_f = RetardedPhononKernel(model.modes, times[2], P_fine)
    k_mid_f = measure_observables ? RetardedPhononKernel(model.modes, bf, P_fine) : nothing
    mode_traces = Float64[tr(m.coupling) for m in model.modes]

    k_pos = size(fac.B_pos, 2)
    k_neg = size(fac.B_neg, 2)
    n_modes = length(model.modes)
    inv_rt2 = inv(sqrt(2.0))

    rng = Xoshiro(seed)
    seeds = [rand(rng, UInt64) for _ in 1:n_paths]

    s_cl = Vector{Float64}(undef, n_paths); l_cl = Vector{Float64}(undef, n_paths)
    s_ch = Vector{Float64}(undef, n_paths); l_ch = Vector{Float64}(undef, n_paths)
    s_fl = Vector{Float64}(undef, n_paths); l_fl = Vector{Float64}(undef, n_paths)
    s_fh = Vector{Float64}(undef, n_paths); l_fh = Vector{Float64}(undef, n_paths)
    mids = measure_observables ? Vector{Any}(undef, n_paths) : nothing

    function make_paired_scr()
        return (;
            Vc1=zeros(ComplexF64, M, n_cols), Vc2=zeros(ComplexF64, M, n_cols),
            Vf1=zeros(ComplexF64, M, n_cols), Vf2=zeros(ComplexF64, M, n_cols),
            V_mid=zeros(ComplexF64, M, n_cols),
            ws=Opath.Core.OrbitalLRFEPWorkspace(M, n_cols, fac.R_eff),
            hess_A=Matrix{ComplexF64}(undef, n_cols, n_cols),
            hess_v=Vector{ComplexF64}(undef, n_cols),
            hess_w=Vector{ComplexF64}(undef, n_cols),
            hess_f=Matrix{ComplexF64}(undef, n_cols + 1, n_cols + 1),
            hess_e=Vector{ComplexF64}(undef, n_cols + 1),
            xi_p1=zeros(Float64, k_pos), xi_p2=zeros(Float64, k_pos), xi_pc=zeros(Float64, k_pos),
            xi_n1=zeros(Float64, k_neg), xi_n2=zeros(Float64, k_neg), xi_nc=zeros(Float64, k_neg),
            Yp1=zeros(Float64, fac.R_eff), Yp2=zeros(Float64, fac.R_eff), Ypc=zeros(Float64, fac.R_eff),
            Yn1=zeros(Float64, fac.R_eff), Yn2=zeros(Float64, fac.R_eff), Ync=zeros(Float64, fac.R_eff),
            eta_f=zeros(Float64, P_fine), eta_c=zeros(Float64, P_coarse),
            phi_lc=zeros(Float64, P_coarse, n_modes), phi_hc=zeros(Float64, P_coarse, n_modes),
            phi_lf=zeros(Float64, P_fine, n_modes), phi_hf=zeros(Float64, P_fine, n_modes),
            phi_mid=zeros(Float64, P_fine, n_modes),
        )
    end

    function run_paired_range!(lo_idx::Int, hi_idx::Int, scr)
        centered = cmodel.el_centered
        has_el_shift = centered.has_scalar_shift
        has_ph_shift = cmodel.has_phonon_shift
        o_bar = cmodel.o_bar

        @inbounds for idx in lo_idx:hi_idx
            p_rng = Xoshiro(seeds[idx])
            fill!(scr.Vc1, 0); fill!(scr.Vc2, 0); fill!(scr.Vf1, 0); fill!(scr.Vf2, 0)
            for i in 1:n_cols
                scr.Vc1[i, i] = 1; scr.Vc2[i, i] = 1
                scr.Vf1[i, i] = 1; scr.Vf2[i, i] = 1
            end
            if measure_observables
                fill!(scr.V_mid, 0)
                for i in 1:n_cols
                    scr.V_mid[i, i] = 1
                end
            end

            for a in 1:n_modes
                randn!(p_rng, scr.eta_f)
                mul!(view(scr.phi_lf, :, a), k_lo_f.cholesky_L[a], scr.eta_f)
                mul!(view(scr.phi_hf, :, a), k_hi_f.cholesky_L[a], scr.eta_f)
                if measure_observables && k_mid_f !== nothing
                    mul!(view(scr.phi_mid, :, a), k_mid_f.cholesky_L[a], scr.eta_f)
                end
                for s in 1:P_coarse
                    scr.eta_c[s] = (scr.eta_f[2 * s - 1] + scr.eta_f[2 * s]) * inv_rt2
                end
                mul!(view(scr.phi_lc, :, a), k_lo_c.cholesky_L[a], scr.eta_c)
                mul!(view(scr.phi_hc, :, a), k_hi_c.cholesky_L[a], scr.eta_c)
            end

            ln_c1 = 0.0; ln_c2 = 0.0; ln_f1 = 0.0; ln_f2 = 0.0; ln_mid = 0.0
            fp_c = 0.0; fn_c = 0.0; fp_f = 0.0; fn_f = 0.0
            sc_p_c = 0.0; sc_n_c = 0.0; sc_p_f = 0.0; sc_n_f = 0.0
            ph_sc_lc = 0.0; ph_sc_hc = 0.0; ph_sc_lf = 0.0; ph_sc_hf = 0.0; ph_sc_mid = 0.0
            ph_full_lc = 0.0; ph_full_hc = 0.0; ph_full_lf = 0.0; ph_full_hf = 0.0; ph_full_mid = 0.0

            for s in 1:P_coarse
                need_V_mid_bind = (n_partial == 0 && measure_observables && n_up == n_dn && n_up < fac.M && cmodel.centering_mode === :none)
                (N == 0 && !need_V_mid_bind) && break
                randn!(p_rng, scr.xi_p1); randn!(p_rng, scr.xi_p2)
                randn!(p_rng, scr.xi_n1); randn!(p_rng, scr.xi_n2)
                for k in 1:k_pos
                    scr.xi_pc[k] = (scr.xi_p1[k] + scr.xi_p2[k]) * inv_rt2
                end
                for k in 1:k_neg
                    scr.xi_nc[k] = (scr.xi_n1[k] + scr.xi_n2[k]) * inv_rt2
                end
                Opath.Core.lrfep_field!(scr.Yp1, fac.B_pos, scr.xi_p1)
                Opath.Core.lrfep_field!(scr.Yp2, fac.B_pos, scr.xi_p2)
                Opath.Core.lrfep_field!(scr.Ypc, fac.B_pos, scr.xi_pc)
                Opath.Core.lrfep_field!(scr.Yn1, fac.B_neg, scr.xi_n1)
                Opath.Core.lrfep_field!(scr.Yn2, fac.B_neg, scr.xi_n2)
                Opath.Core.lrfep_field!(scr.Ync, fac.B_neg, scr.xi_nc)

                if has_el_shift
                    sc_p_c += dot(centered.s_pos, scr.xi_pc)
                    sc_n_c += dot(centered.s_neg, scr.xi_nc)
                    sc_p_f += dot(centered.s_pos, scr.xi_p1) + dot(centered.s_pos, scr.xi_p2)
                    sc_n_f += dot(centered.s_neg, scr.xi_n1) + dot(centered.s_neg, scr.xi_n2)
                end
                if full_coeffs !== nothing
                    fp_c += dot(full_coeffs, scr.Ypc)
                    fn_c += dot(full_coeffs, scr.Ync)
                    fp_f += dot(full_coeffs, scr.Yp1) + dot(full_coeffs, scr.Yp2)
                    fn_f += dot(full_coeffs, scr.Yn1) + dot(full_coeffs, scr.Yn2)
                end
                sf1 = 2 * s - 1
                sf2 = 2 * s
                if has_ph_shift
                    for a in 1:n_modes
                        oa = o_bar[a]
                        ph_sc_lc += oa * scr.phi_lc[s, a]
                        ph_sc_hc += oa * scr.phi_hc[s, a]
                        ph_sc_lf += oa * (scr.phi_lf[sf1, a] + scr.phi_lf[sf2, a])
                        ph_sc_hf += oa * (scr.phi_hf[sf1, a] + scr.phi_hf[sf2, a])
                        if measure_observables
                            ph_sc_mid += oa * (scr.phi_mid[sf1, a] + scr.phi_mid[sf2, a])
                        end
                    end
                end
                if n_full > 0
                    for a in 1:n_modes
                        tr_a = mode_traces[a]
                        ph_full_lc += scr.phi_lc[s, a] * tr_a
                        ph_full_hc += scr.phi_hc[s, a] * tr_a
                        ph_full_lf += (scr.phi_lf[sf1, a] + scr.phi_lf[sf2, a]) * tr_a
                        ph_full_hf += (scr.phi_hf[sf1, a] + scr.phi_hf[sf2, a]) * tr_a
                        if measure_observables
                            ph_full_mid += (scr.phi_mid[sf1, a] + scr.phi_mid[sf2, a]) * tr_a
                        end
                    end
                end
                if n_partial > 0
                    _apply_elph_slice!(scr.Vc1, Hc[1], centered, model.modes, scr.Ypc, scr.Ync,
                        view(scr.phi_lc, s, :), hr_c[1], Sc[1], scr.ws)
                    ln_c1 += Opath.Core.lrfep_rescale!(scr.Vc1)
                    _apply_elph_slice!(scr.Vc2, Hc[2], centered, model.modes, scr.Ypc, scr.Ync,
                        view(scr.phi_hc, s, :), hr_c[2], Sc[2], scr.ws)
                    ln_c2 += Opath.Core.lrfep_rescale!(scr.Vc2)

                    _apply_elph_slice!(scr.Vf1, Hf[1], centered, model.modes, scr.Yp1, scr.Yn1,
                        view(scr.phi_lf, sf1, :), hr_f[1], Sf[1], scr.ws)
                    ln_f1 += Opath.Core.lrfep_rescale!(scr.Vf1)
                    _apply_elph_slice!(scr.Vf1, Hf[1], centered, model.modes, scr.Yp2, scr.Yn2,
                        view(scr.phi_lf, sf2, :), hr_f[1], Sf[1], scr.ws)
                    ln_f1 += Opath.Core.lrfep_rescale!(scr.Vf1)

                    _apply_elph_slice!(scr.Vf2, Hf[2], centered, model.modes, scr.Yp1, scr.Yn1,
                        view(scr.phi_hf, sf1, :), hr_f[2], Sf[2], scr.ws)
                    ln_f2 += Opath.Core.lrfep_rescale!(scr.Vf2)
                    _apply_elph_slice!(scr.Vf2, Hf[2], centered, model.modes, scr.Yp2, scr.Yn2,
                        view(scr.phi_hf, sf2, :), hr_f[2], Sf[2], scr.ws)
                    ln_f2 += Opath.Core.lrfep_rescale!(scr.Vf2)
                end

                need_V_mid_bind = (n_partial == 0 && measure_observables && n_up == n_dn && n_up < fac.M && cmodel.centering_mode === :none)
                if measure_observables && H_mid !== nothing && (n_partial > 0 || need_V_mid_bind)
                    _apply_elph_slice!(scr.V_mid, H_mid, centered, model.modes, scr.Yp1, scr.Yn1,
                        view(scr.phi_mid, sf1, :), hr_mid, S_mid, scr.ws)
                    ln_mid += Opath.Core.lrfep_rescale!(scr.V_mid)
                    _apply_elph_slice!(scr.V_mid, H_mid, centered, model.modes, scr.Yp2, scr.Yn2,
                        view(scr.phi_mid, sf2, :), hr_mid, S_mid, scr.ws)
                    ln_mid += Opath.Core.lrfep_rescale!(scr.V_mid)
                end
            end

            c1 = Opath.Core.lrfep_record_path_endpoint!(scr, scr.Vc1, ln_c1, times[1], energy_ref,
                N, n_partial, n_full, up_rem, dn_rem, fp_c, fn_c, sc_p_c, sc_n_c, 2 * hr_c[1])
            c2 = Opath.Core.lrfep_record_path_endpoint!(scr, scr.Vc2, ln_c2, times[2], energy_ref,
                N, n_partial, n_full, up_rem, dn_rem, fp_c, fn_c, sc_p_c, sc_n_c, 2 * hr_c[2])
            f1 = Opath.Core.lrfep_record_path_endpoint!(scr, scr.Vf1, ln_f1, times[1], energy_ref,
                N, n_partial, n_full, up_rem, dn_rem, fp_f, fn_f, sc_p_f, sc_n_f, 2 * hr_f[1])
            f2 = Opath.Core.lrfep_record_path_endpoint!(scr, scr.Vf2, ln_f2, times[2], energy_ref,
                N, n_partial, n_full, up_rem, dn_rem, fp_f, fn_f, sc_p_f, sc_n_f, 2 * hr_f[2])

            s_cl[idx], l_cl[idx] = (c1[1], c1[2] - ph_sc_lc + n_full * ph_full_lc)
            s_ch[idx], l_ch[idx] = (c2[1], c2[2] - ph_sc_hc + n_full * ph_full_hc)
            s_fl[idx], l_fl[idx] = (f1[1], f1[2] - ph_sc_lf + n_full * ph_full_lf)
            s_fh[idx], l_fh[idx] = (f2[1], f2[2] - ph_sc_hf + n_full * ph_full_hf)

            if measure_observables
                mids[idx] = _eval_mid_observables(
                    scr.V_mid, fac.M, n_partial, n_full, up_rem, dn_rem, n_up, n_dn,
                    ln_mid, bf, energy_ref, hr_mid, fn_f, fp_f, sc_n_f, sc_p_f,
                    ph_full_mid, ph_sc_mid, cmodel.centering_mode, pair_form_factors,
                )
            end
        end
    end

    _run_ranges!(run_paired_range!, make_paired_scr, n_paths)
    fine_batch = (; h, energy_ref, s_lo=s_fl, l_lo=l_fl, s_hi=s_fh, l_hi=l_fh, mids)
    fine_sum = _summarize_elph_batch(fine_batch, model.modes, M, n_up, n_dn, bf, pair_form_factors)
    return _paired_summary(fine_sum, s_cl, l_cl, s_ch, l_ch, h, bf,
        P_coarse, P_fine, use_richardson)
end
