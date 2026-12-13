@testset "Exact 1-site atomic polaron and bipolaron limits" begin
    eps0 = -0.3
    U_val = 0.8
    om = 1.4
    g = 0.7
    beta = 1.8
    m1 = hubbard_holstein_model(1; t=0.0, U=U_val, omega=om, g=g, eps0=eps0, periodic=false)
    ph0 = free_phonon_thermo(m1.modes, beta)

    # Single electron polaron: exact E_el = eps0 - g^2 / omega (0 variance under Hartree shift!)
    r1 = run_elph_lrfep(m1, 1, 0, beta; P=12, n_paths=128, centering=:hartree, seed=101)
    exact_u1 = eps0 - g^2 / om + ph0.energy
    exact_f1 = eps0 - g^2 / om + ph0.free_energy
    @test r1.energy ≈ exact_u1 atol=1e-10
    @test r1.free_energy ≈ exact_f1 atol=1e-10
    @test r1.energy_se < 1e-10

    # Two-electron bipolaron: exact E_el = 2*eps0 + U - 4*g^2 / omega
    r2 = run_elph_lrfep(m1, 1, 1, beta; P=12, n_paths=512, centering=:hartree, seed=102)
    exact_u2 = 2 * eps0 + U_val - 4 * g^2 / om + ph0.energy
    exact_f2 = 2 * eps0 + U_val - 4 * g^2 / om + ph0.free_energy
    @test r2.energy ≈ exact_u2 atol=1e-10
    @test r2.free_energy ≈ exact_f2 atol=1e-10
    @test r2.energy_se < 1e-10

    # Exact uncentered correlated pair binding Delta_pair = 2 g^2 / omega - U:
    m1_zeroU = hubbard_holstein_model(1; t=0.0, U=0.0, omega=om, g=g, eps0=eps0, periodic=false)
    r0_unc = run_elph_lrfep(m1_zeroU, 0, 0, beta; P=12, n_paths=1024, centering=:none, seed=103)
    @test abs(r0_unc.observables.pair_binding_energy - (2 * g^2 / om)) < max(3.5 * r0_unc.observables.pair_binding_se, 0.01)
end
