@testset "Exact canonical 1-RDM and pairing contractions" begin
    rng = MersenneTwister(11)
    A_sym = Symmetric(randn(rng, 4, 4)) |> Matrix
    A_real = randn(rng, 4, 4)
    A_cplx = randn(rng, ComplexF64, 4, 4)
    # Defective Jordan-block matrix testing contour DFT fallback:
    A_jord = ComplexF64[1.2 1.0 0.0 0.0; 0.0 1.2 1.0 0.0; 0.0 0.0 1.2 0.0; 0.0 0.0 0.0 0.6]

    Delta_s = ComplexF64[1 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 1] ./ 2.0
    Delta_ex = ComplexF64[0 1 0 0; 1 0 0 -1; 0 0 0 1; 0 -1 1 0] ./ 2.0

    for U in (ComplexF64.(exp(0.3 .* A_sym)), ComplexF64.(A_real), A_cplx, A_jord)
        for n in 0:4
            res = canonical_one_rdm(U, n)
            en_ref, G_ref = _fock_canonical_1rdm_exact(U, n)
            @test res.e_n ≈ en_ref rtol=1e-10 atol=1e-11
            @test res.G ≈ G_ref atol=1e-10
            @test tr(res.G) ≈ ComplexF64(n) atol=1e-10
        end
    end

    obs = measure_path_observables(ComplexF64.(exp(0.25 .* A_sym)), 2, 2;
        pair_form_factors=[Delta_s, Delta_ex])
    @test obs.S_pair ≈ obs.form_factor_pair[1] atol=1e-11
    @test sum(obs.density) ≈ 4.0 atol=1e-10
    @test sum(obs.N_corr) ≈ 16.0 atol=1e-10
end
