function _elph_sample_batch(
    cmodel::_CenteredElPhModel,
    modes::Vector{PhononMode},
    n_up::Int,
    n_dn::Int,
    beta::Float64,
    P::Int,
    n_paths::Int,
    measure_obs::Bool,
    pair_form_factors,
    seed::Int,
)
    (; fac, N, n_full, up_rem, dn_rem, n_partial, n_cols, h, times, eig,
        full_coeffs, energy_ref) = _sector_setup(cmodel, n_up, n_dn, beta, measure_obs)
    M = fac.M
    tau = (times[1] / P, times[2] / P)
    tau_mid = beta / P
    hr = (sqrt(tau[1]) / 2, sqrt(tau[2]) / 2)
    hr_mid = sqrt(tau_mid) / 2
    H_mats = ntuple(j -> Opath.Core.lrfep_onebody_step_real(eig, tau[j]), 2)
    H_mid = measure_obs ? Opath.Core.lrfep_onebody_step_real(eig, tau_mid) : nothing
    S_mats = ntuple(j -> Opath.Core.lrfep_shell_step(fac, tau[j]), 2)
    S_mid = measure_obs ? Opath.Core.lrfep_shell_step(fac, tau_mid) : nothing

    kern_lo = RetardedPhononKernel(modes, times[1], P)
    kern_hi = RetardedPhononKernel(modes, times[2], P)
    kern_mid = measure_obs ? RetardedPhononKernel(modes, beta, P) : nothing
    mode_traces = Float64[tr(m.coupling) for m in modes]

    k_pos = size(fac.B_pos, 2)
    k_neg = size(fac.B_neg, 2)
    n_modes = length(modes)

    rng = Xoshiro(seed)
    seeds = [rand(rng, UInt64) for _ in 1:n_paths]

    s_lo = Vector{Float64}(undef, n_paths); l_lo = Vector{Float64}(undef, n_paths)
    s_hi = Vector{Float64}(undef, n_paths); l_hi = Vector{Float64}(undef, n_paths)
    mids = measure_obs ? Vector{Any}(undef, n_paths) : nothing

    function run_range!(lo_idx::Int, hi_idx::Int, scr)
        @inbounds for idx in lo_idx:hi_idx
            p_rng = Xoshiro(seeds[idx])
            g1, g2, md = _elph_single_grid_path!(
                scr, cmodel, modes, kern_lo, kern_hi, kern_mid,
                P, n_up, n_dn, N, n_cols, n_partial, n_full, up_rem, dn_rem,
                times, beta, hr, hr_mid, H_mats, H_mid, S_mats, S_mid,
                full_coeffs, mode_traces, energy_ref, measure_obs, pair_form_factors, p_rng,
            )
            s_lo[idx], l_lo[idx] = g1
            s_hi[idx], l_hi[idx] = g2
            if measure_obs
                mids[idx] = md
            end
        end
    end

    make_scratch() = _make_elph_scratch(M, n_cols, fac.R_eff, k_pos, k_neg, P, n_modes)
    _run_ranges!(run_range!, make_scratch, n_paths)
    return (; h, energy_ref, s_lo, l_lo, s_hi, l_hi, mids)
end
