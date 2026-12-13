@testset "Bath to retarded field" begin
    for P in (2, 5, 8), w in (1e-8, 1.4)
        beta = 1.0
        path = reshape(collect(1.0:P) .- (P+1)/2, 1, 1, P)
        bath = ScalarPhononBath([w], x -> (x[1],); G_bound=P^2/w)
        action = feynman_vernon_action_and_dSdbeta(path, beta, bath)
        kernel = RetardedPhononKernel([PhononMode(w, ones(1,1))], beta, P)
        L = only(kernel.cholesky_L)
        @test sum(abs2, L' * vec(path)) / 2 ≈ action.S_fv rtol=1e-11
        @test (L * L') * ones(P) ≈ fill(only(kernel.row_sums), P)
    end
end

@testset "Root thermal FCI with a decoupled oscillator" begin
    beta = 1.7
    h = [-0.45 -0.2; -0.2 0.3]
    ham = ISDFHamiltonian(h, Float64[], Matrix{Float64}[]; E_nn=0.17)
    modes = [PhononMode(1.4, zeros(2,2))]
    model = ElectronPhononModel(ham, modes)
    baseline = free_phonon_thermo(modes, beta)
    before = BLAS.get_num_threads()
    for (up, dn) in ((1, 1), (0, 2), (2, 1))
        exact = solve_isdf_thermal_fci(ham, up, dn, beta)
        single = run_elph_lrfep(model, up, dn, beta; P=4, n_paths=16, centering=:none)
        paired = solve_superconducting_lrfep(model, up, dn, beta;
            P_coarse=2, n_paths=16, centering=:none)
        for result in (single, paired)
            # Energy and logZ use a symmetric beta step of 0.001 beta.
            @test result.free_energy - baseline.free_energy ≈ exact.free_energy atol=2e-6
            @test result.energy - baseline.energy ≈ exact.energy atol=2e-6
            @test sum(result.observables.density) ≈ up + dn atol=2e-12
            @test result.logZ ≈ -beta * result.free_energy atol=2e-12
        end
    end
    @test BLAS.get_num_threads() == before
    @test_throws DimensionMismatch run_elph_lrfep(model, 1, 1, beta; pair_form_factors=[ones(1,1)])
    @test_throws ArgumentError run_elph_lrfep(model, 1, 1, beta; n_paths=7)
    @test_throws ArgumentError solve_superconducting_lrfep(model, 1, 1, beta; P_coarse=1)
    @test_throws ArgumentError PhononMode(1.0, fill(big"1e400",1,1))
    @test_throws ArgumentError ElectronPhononModel([1.0 2.0; 0.0 1.0], modes)
    @test_throws ArgumentError multiband_superconductor_model(h, [0.,0.], Float64[],
        Matrix{Float64}[]; V_inter=[0. 1.; 2. 0.])
end

@testset "Free oscillator numerical limits" begin
    cold = free_phonon_thermo([PhononMode(1.0, zeros(1,1))], 80.0)
    @test cold.logZ ≈ exp(-80.0)
    hot = free_phonon_thermo([PhononMode(1e-180, zeros(1,1))], 1e-160)
    @test hot.logZ ≈ 340log(10.0)
    @test hot.energy ≈ 1e160
end
