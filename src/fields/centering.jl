struct _CenteredElPhModel
    el_centered::Opath.Core.LRFEPCompactCentered
    o_bar::Vector{Float64}
    has_phonon_shift::Bool
    centering_mode::Symbol
end

"""
    _center_elph_model(model::ElectronPhononModel, n_up::Int, n_dn::Int, beta::Float64, mode::Symbol)

Zero-bias fixed-particle-number saddle-point centering for both the electronic ISDF
interaction and the retarded phonon influence functional:
- Shifting `phi_a = tilde_phi_a + (2 * dtau * o_bar[a] / omega_a) * ones(P)` via the
  exact row-sum identity `(Sigma_a * 1)_s = 2 * dtau / omega_a` folds the mean polaronic
  attraction `-(2 * o_bar[a] / omega_a) * G^(a)` into `H1` and `+(o_bar[a]^2 / omega_a)`
  into `E_nn`, while subtracting `o_bar[a] * sum_s tilde_phi_a[s]` in the fixed-N sector.
"""
function _center_elph_model(
    model::ElectronPhononModel,
    n_up::Int,
    n_dn::Int,
    beta::Float64,
    mode::Symbol,
)
    mode in (:hartree, :uniform, :none) ||
        throw(ArgumentError("centering must be :hartree, :uniform, or :none"))
    fac = model.el_factor
    M = fac.M
    N = n_up + n_dn
    n_modes = length(model.modes)

    if mode === :none || N == 0
        return _CenteredElPhModel(
            Opath.Core.lrfep_as_compact(fac),
            zeros(Float64, n_modes),
            false,
            mode,
        )
    end

    o_bar = Vector{Float64}(undef, n_modes)
    if mode === :uniform || n_modes == 0
        for a in 1:n_modes
            o_bar[a] = (Float64(N) / Float64(M)) * tr(model.modes[a].coupling)
        end
    else
        # Self-consistent 3-step thermal HF estimate including static polaronic attraction
        # yields a tight, deterministic zero-bias shift o_bar for every phonon mode.
        H1_raw_cur = copy(fac.H1_raw)
        H1_eff_cur = copy(fac.H1_eff)
        fill!(o_bar, 0.0)
        for _ in 1:4
            fac_tmp = Opath.OrbitalLRFEPFactor(
                M, fac.R_piv, fac.R_eff, H1_raw_cur, H1_eff_cur, fac.E_nn,
                fac.pivots, fac.B_pos, fac.B_neg, fac.shell_Q, fac.shell_M,
            )
            gamma_up, gamma_dn, _, _ = Opath.Core.lrfep_thermal_hf_rdms(fac_tmp, n_up, n_dn, beta)
            gamma_tot = gamma_up .+ gamma_dn
            copyto!(H1_raw_cur, fac.H1_raw)
            copyto!(H1_eff_cur, fac.H1_eff)
            for a in 1:n_modes
                pm = model.modes[a]
                oa = dot(pm.coupling, gamma_tot)
                o_bar[a] = oa
                c = -(2.0 * oa) / pm.omega
                H1_raw_cur .+= c .* pm.coupling
                H1_eff_cur .+= c .* pm.coupling
            end
        end
    end

    H1_raw_s = copy(fac.H1_raw)
    H1_eff_s = copy(fac.H1_eff)
    E_nn_s = fac.E_nn
    for a in 1:n_modes
        iszero(o_bar[a]) && continue
        pm = model.modes[a]
        c = -(2.0 * o_bar[a]) / pm.omega
        H1_raw_s .+= c .* pm.coupling
        H1_eff_s .+= c .* pm.coupling
        E_nn_s += (o_bar[a] * o_bar[a]) / pm.omega
    end
    H1_raw_s .= 0.5 .* (H1_raw_s .+ transpose(H1_raw_s))
    H1_eff_s .= 0.5 .* (H1_eff_s .+ transpose(H1_eff_s))

    fac_shifted = Opath.OrbitalLRFEPFactor(
        M, fac.R_piv, fac.R_eff, H1_raw_s, H1_eff_s, E_nn_s,
        fac.pivots, fac.B_pos, fac.B_neg, fac.shell_Q, fac.shell_M,
    )
    el_centered = Opath.Core.lrfep_apply_centering_compact(fac_shifted, n_up, n_dn, beta, mode)
    has_ph_shift = any(!iszero, o_bar)
    return _CenteredElPhModel(el_centered, o_bar, has_ph_shift, mode)
end
