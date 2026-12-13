using Opath, FeynmanVernonBath, OpathElectronPhonon

omega, g, beta = 1.4, 0.7, 1.8
h = ISDFHamiltonian(fill(-0.3, 1, 1), [0.8], [ones(1, 1)])
model = ElectronPhononModel(h, [PhononMode(omega, fill(g, 1, 1))])
free = free_phonon_thermo(model.modes, beta)

for down in 0:1
    charge = 1 + down
    source = charge * g
    bath = ScalarPhononBath([omega], R -> (source,); G_bound=source^2 / omega)
    shift = feynman_vernon_action_and_dSdbeta(zeros(1, 1, 8), beta, bath)
    exact = solve_isdf_thermal_fci(h, 1, down, beta)
    result = run_elph_lrfep(model, 1, down, beta;
        P=8, n_paths=64, centering=:hartree, seed=101)
    @assert abs(result.energy - (exact.energy + shift.E_fv + free.energy)) < 1e-10
    @assert abs(result.free_energy - (exact.free_energy - shift.S_fv/beta + free.free_energy)) < 1e-10
    @show charge shift.E_fv result.energy result.free_energy
end
