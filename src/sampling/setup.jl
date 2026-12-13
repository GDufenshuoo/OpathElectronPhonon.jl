function _validate_run(model, n_up, n_dn, beta, n_paths, form_factors)
    M = model.el_factor.M
    0 <= n_up <= M && 0 <= n_dn <= M ||
        throw(ArgumentError("spin counts ($n_up, $n_dn) must satisfy 0 <= n_up, n_dn <= $M"))
    bf = Float64(beta)
    isfinite(bf) && bf > 0.0 || throw(ArgumentError("beta must be finite and > 0"))
    n_paths >= 8 || throw(ArgumentError("n_paths must be >= 8"))
    if !isnothing(form_factors)
        for form in form_factors
            size(form) == (M, M) || throw(DimensionMismatch("pair form must be $M × $M"))
            all(isfinite, form) || throw(ArgumentError("pair forms must be finite"))
        end
    end
    return M, bf
end

# A full spin sector contributes through the trace of each generator.
# Empty sectors still need a propagator for adjacent-sector binding ratios.
function _sector_setup(cmodel, n_up, n_dn, beta, measure_obs)
    fac = cmodel.el_centered.factor
    M = fac.M
    N = n_up + n_dn
    n_full = Int(n_up == M) + Int(n_dn == M)
    up_rem = n_up == M ? 0 : n_up
    dn_rem = n_dn == M ? 0 : n_dn
    n_partial = up_rem + dn_rem
    binding = measure_obs && n_up == n_dn && n_up < M && cmodel.centering_mode === :none
    n_cols = n_partial > 0 || binding ? M : 0
    h = 1.0e-3 * beta
    times = (beta - h, beta + h)
    eig = eigen(Symmetric(fac.H1_eff))
    E_nn = fac.E_nn
    full_coeffs = nothing
    if n_full > 0
        shell_tr = fac.shell_M === nothing ? 0.0 : tr(fac.shell_M)
        E_nn += n_full * (tr(fac.H1_eff) + shell_tr)
        full_coeffs = vec(sum(abs2, fac.pivots; dims=1))
    end
    energy_ref = muladd(n_partial, first(eig.values), E_nn)
    return (; fac, N, n_full, up_rem, dn_rem, n_partial, n_cols, h, times, eig,
        full_coeffs, energy_ref)
end

# Each path owns its seed. Each task owns its scratch space.
# Do not change process-wide BLAS settings while other callers may be running.
function _run_ranges!(run_range!, make_scratch, n_paths)
    if nthreads() == 1 || n_paths < 4
        run_range!(1, n_paths, make_scratch())
        return
    end
    nt = min(nthreads(), n_paths)
    chunk = clamp(cld(n_paths, 8 * nt), 1, 8)
    cursor = Atomic{Int}(1)
    @sync for _ in 1:nt
        Threads.@spawn begin
            scratch = make_scratch()
            while true
                lo = atomic_add!(cursor, chunk)
                lo > n_paths && break
                run_range!(lo, min(n_paths, lo + chunk - 1), scratch)
            end
        end
    end
end
