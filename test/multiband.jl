@testset "Multi-band superconductor model & threaded parity" begin
    # 4-orbital 2-band superconductor: orbitals (1,2) in band alpha, (3,4) in band beta
    H1 = [
        -0.2  -1.0   0.0  -0.25;
        -1.0  -0.2  -0.25  0.0;
         0.0  -0.25  0.3  -0.8;
        -0.25  0.0  -0.8   0.3
    ]
    U_intra = [0.4, 0.4, 0.3, 0.3]
    oms = [1.5, 2.2, 1.8]
    # Intra-band Holstein & inter-band optical phonon coupling matrices
    G1 = diagm(0 => [0.55, 0.55, 0.0, 0.0])
    G2 = diagm(0 => [0.0, 0.0, 0.45, 0.45])
    G3 = [0.0 0.0 0.35 0.0; 0.0 0.0 0.0 -0.35; 0.35 0.0 0.0 0.0; 0.0 -0.35 0.0 0.0]

    mb = multiband_superconductor_model(H1, U_intra, oms, [G1, G2, G3])
    # s-wave and s+- pairing form factors
    Delta_swave = Matrix{Float64}(I, 4, 4) ./ 2.0
    Delta_spm = diagm(0 => [1.0, 1.0, -1.0, -1.0]) ./ 2.0

    sol = solve_superconducting_lrfep(mb, 2, 2, 1.5;
        P_coarse=6, n_paths=512, centering=:hartree,
        pair_form_factors=[Delta_swave, Delta_spm], seed=700)
    @test isfinite(sol.energy) && isfinite(sol.energy_se) && sol.energy_se > 0.0
    @test isfinite(sol.free_energy) && isfinite(sol.trotter_err_est)
    @test sol.observables.S_pair > 0.0 && sol.observables.form_factor_pair[2] > 0.0
    @test isfinite(sol.observables.spin_gap_J) && sol.observables.spin_gap_J > 0.0
    @test sol.ess > 50.0

    if nthreads() > 1
        # Threaded run must match serial path seeds to machine precision:
        cm_p = OpathElectronPhonon._center_elph_model(mb, 2, 2, 1.5, :hartree)
        batch_mt = OpathElectronPhonon._elph_sample_batch(
            cm_p, mb.modes, 2, 2, 1.5, 6, 32, true, [Delta_swave], 919,
        )
        rng_ser = Xoshiro(919)
        seeds_ser = [rand(rng_ser, UInt64) for _ in 1:32]
        eig_p = eigen(Symmetric(cm_p.el_centered.factor.H1_eff))
        times_p = (1.5 - 1.5e-3, 1.5 + 1.5e-3)
        tau_p = (times_p[1] / 6, times_p[2] / 6)
        hr_p = (sqrt(tau_p[1]) / 2, sqrt(tau_p[2]) / 2)
        H_p = ntuple(j -> Opath.Core._lrfep_onebody_step_real(eig_p, tau_p[j]), 2)
        S_p = (nothing, nothing)
        scr_s = OpathElectronPhonon._make_elph_scratch(4, 4, cm_p.el_centered.factor.R_eff,
            size(cm_p.el_centered.factor.B_pos, 2), size(cm_p.el_centered.factor.B_neg, 2), 6, length(mb.modes))
        k_lo_p = RetardedPhononKernel(mb.modes, times_p[1], 6)
        k_hi_p = RetardedPhononKernel(mb.modes, times_p[2], 6)
        k_mid_p = RetardedPhononKernel(mb.modes, 1.5, 6)
        eref_p = muladd(4, first(eig_p.values), cm_p.el_centered.factor.E_nn)
        H_mid_p = Opath.Core._lrfep_onebody_step_real(eig_p, 1.5 / 6)
        l_lo_ser = Float64[]; l_hi_ser = Float64[]
        for idx in 1:32
            g1, g2, _ = OpathElectronPhonon._elph_single_grid_path!(
                scr_s, cm_p, mb.modes, k_lo_p, k_hi_p, k_mid_p,
                6, 2, 2, 4, 4, 4, 0, 2, 2, times_p, 1.5, hr_p, sqrt(1.5 / 6) / 2,
                H_p, H_mid_p, S_p, nothing, nothing, Float64[tr(m.coupling) for m in mb.modes],
                eref_p, true, [Delta_swave], Xoshiro(seeds_ser[idx]),
            )
            push!(l_lo_ser, g1[2]); push!(l_hi_ser, g2[2])
        end
        @test batch_mt.l_lo ≈ l_lo_ser atol=1e-13
        @test batch_mt.l_hi ≈ l_hi_ser atol=1e-13
    end
end
