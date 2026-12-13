using OpathElectronPhonon, LinearAlgebra

h = [-0.2 -1.0 0.0 -0.25; -1.0 -0.2 -0.25 0.0;
     0.0 -0.25 0.3 -0.8; -0.25 0.0 -0.8 0.3]
G = [diagm([0.55, 0.55, 0.0, 0.0]), diagm([0.0, 0.0, 0.45, 0.45]),
     [0.0 0 0.35 0; 0 0 0 -0.35; 0.35 0 0 0; 0 -0.35 0 0]]
model = multiband_superconductor_model(h, [0.4, 0.4, 0.3, 0.3], [1.5, 2.2, 1.8], G)
forms = [diagm(ones(4))/2, diagm([1.0, 1.0, -1.0, -1.0])/2]
r = solve_superconducting_lrfep(model, 2, 2, 1.5;
    P_coarse=6, n_paths=512, pair_form_factors=forms, seed=700)
@assert isapprox(sum(r.observables.density), 4; atol=1e-10)
@show r.observables.form_factor_pair r.observables.form_factor_pair_se
