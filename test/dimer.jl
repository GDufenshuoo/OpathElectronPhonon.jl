@testset "Hubbard-Holstein dimer vs truncated exact diagonalization" begin
    t, om, g, beta = 1.0, 1.8, 0.75, 1.2
    Delta_s = [1.0 0.0; 0.0 1.0] ./ sqrt(2.0)

    # Case A: Pure Holstein (U = 0.0) -> strictly sign-free (avg_sign == 1.0)
    m_u0 = hubbard_holstein_model(2; t=t, U=0.0, omega=om, g=g, periodic=false)
    fci_u0 = _exact_2site_hubbard_holstein(t, 0.0, om, g, beta, 1, 1; n_cut=12, pair_form_factors=[Delta_s])
    sol_u0 = solve_superconducting_lrfep(m_u0, 1, 1, beta;
        P_coarse=8, n_paths=2048, use_richardson=true, centering=:hartree,
        pair_form_factors=[Delta_s], seed=2026)

    @test sol_u0.avg_sign == 1.0
    @test abs(sol_u0.energy - fci_u0.energy) < max(3.5 * sol_u0.energy_se, 8.0e-3)
    @test abs(sol_u0.free_energy - fci_u0.free_energy) < max(3.5 * sol_u0.free_energy_se, 8.0e-3)
    @test abs(sol_u0.observables.S_pair - fci_u0.S_pair) < max(3.5 * sol_u0.observables.S_pair_se, 5.0e-3)
    @test abs(sol_u0.observables.S_cdw - fci_u0.S_cdw) < max(3.5 * sol_u0.observables.S_cdw_se, 5.0e-3)
    @test sol_u0.observables.form_factor_pair[1] ≈ sol_u0.observables.S_pair atol=1e-11
    @test isfinite(sol_u0.observables.spin_gap_J) && sol_u0.observables.spin_gap_J > 0.0

    # Case B: Repulsive U = 1.2 + Phonons (exact electron-phonon + ISDF competition)
    m_u12 = hubbard_holstein_model(2; t=t, U=1.2, omega=om, g=g, periodic=false)
    fci_u12 = _exact_2site_hubbard_holstein(t, 1.2, om, g, beta, 1, 1; n_cut=12)
    sol_u12 = solve_superconducting_lrfep(m_u12, 1, 1, beta;
        P_coarse=8, n_paths=3072, use_richardson=true, centering=:hartree, seed=2027)
    sol_u12_none = run_elph_lrfep(m_u12, 1, 1, beta;
        P=16, n_paths=3072, centering=:none, seed=2028)

    @test abs(sol_u12.energy - fci_u12.energy) < max(3.5 * sol_u12.energy_se, 0.015)
    @test abs(sol_u12.free_energy - fci_u12.free_energy) < max(3.5 * sol_u12.free_energy_se, 0.015)
    @test abs(sol_u12.observables.S_pair - fci_u12.S_pair) < max(3.5 * sol_u12.observables.S_pair_se, 8.0e-3)
    @test abs(sol_u12.observables.S_cdw - fci_u12.S_cdw) < max(3.5 * sol_u12.observables.S_cdw_se, 8.0e-3)
    # Zero-bias centering must agree statistically with uncentered while controlling variance:
    @test abs(sol_u12_none.energy - fci_u12.energy) < max(4.0 * sol_u12_none.energy_se, 0.03)
    @test sol_u12.ess >= 0.8 * sol_u12_none.ess
    # Phonon suppression of S_cdw / pairing enhancement vs bare Hubbard U=1.2, g=0:
    fci_bare = _exact_2site_hubbard_holstein(t, 1.2, om, 0.0, beta, 1, 1; n_cut=1)
    @test sol_u12.observables.S_pair > fci_bare.S_pair
    @info "2-site Hubbard-Holstein vs ED" U0_err=(sol_u0.energy - fci_u0.energy) U12_err=(sol_u12.energy - fci_u12.energy) ess_hartree=sol_u12.ess ess_none=sol_u12_none.ess
end
