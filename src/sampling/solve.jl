"""
    run_elph_lrfep(model::ElectronPhononModel, n_up::Int, n_dn::Int, beta::Real;
                   P=16, n_paths=1024, centering=:hartree, measure_observables=true,
                   pair_form_factors=nothing, seed=42)

Single-grid finite-temperature LRFEP solver for retarded electron–phonon models.
Combines exact ISDF Coulomb rank-one auxiliary fields, exact `FeynmanVernonBath`
circulant retarded phonon kernels, zero-bias Hartree+phonon centering (when
`centering=:hartree`), Hessenberg exact canonical traces, and multi-threaded
per-path-seeded sampling (`Threads.@spawn`, preferably with one BLAS thread).
"""
function run_elph_lrfep(
    model::ElectronPhononModel,
    n_up::Int,
    n_dn::Int,
    beta::Real;
    P::Int=16,
    n_paths::Int=1024,
    centering::Symbol=:hartree,
    measure_observables::Bool=true,
    pair_form_factors=nothing,
    seed::Int=42,
)
    M, bf = _validate_run(model, n_up, n_dn, beta, n_paths, pair_form_factors)
    P >= 1 || throw(ArgumentError("P must be >= 1"))
    cmodel = _center_elph_model(model, n_up, n_dn, bf, centering)
    batch = _elph_sample_batch(cmodel, model.modes, n_up, n_dn, bf, P, n_paths,
        measure_observables, pair_form_factors, seed)
    return _summarize_elph_batch(batch, model.modes, M, n_up, n_dn, bf, pair_form_factors)
end
