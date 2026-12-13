using OpathElectronPhonon, LinearAlgebra

model = hubbard_holstein_model(2; t=1.0, U=1.2, omega=1.8, g=0.75, periodic=false)
s_wave = Matrix{Float64}(I, 2, 2) / sqrt(2)
r = solve_superconducting_lrfep(model, 1, 1, 1.2; P_coarse=8,
    n_paths=2048, centering=:hartree, pair_form_factors=[s_wave], seed=2026)
o = r.observables
@assert isapprox(o.S_pair, only(o.form_factor_pair); atol=1e-11)
@assert isapprox(sum(o.density), 2; atol=1e-10)
@show r.u_coarse r.u_fine r.energy r.energy_se r.free_energy r.free_energy_se
@show r.avg_sign r.ess r.trotter_err_est o.S_pair o.S_cdw o.spin_gap_J
