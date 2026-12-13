@inline _jw_sign(mask::UInt64, orb::Int)::Float64 =
    iseven(count_ones(mask & ((UInt64(1) << (orb - 1)) - UInt64(1)))) ? 1.0 : -1.0

# Direct Fock-space Slater determinant trace for testing canonical_one_rdm on any M x M matrix U.
function _fock_canonical_1rdm_exact(U::Matrix{ComplexF64}, n::Int)
    M = size(U, 1)
    masks = Opath.Core._enumerate_bitmasks(M, n)
    dim = length(masks)
    index_of = Dict{Int,Int}(m => i for (i, m) in enumerate(masks))

    # Build n-particle determinant matrix F_n(U) directly from minors det(U[occ_r, occ_c]).
    F_n = zeros(ComplexF64, dim, dim)
    for (c, mc) in enumerate(masks), (r, mr) in enumerate(masks)
        occ_r = Opath.Core._occ_list(mr, M)
        occ_c = Opath.Core._occ_list(mc, M)
        F_n[r, c] = n == 0 ? one(ComplexF64) : det(U[occ_r, occ_c])
    end
    e_n = tr(F_n)

    G = zeros(ComplexF64, M, M)
    for j in 1:M, i in 1:M
        # Tr(c_i^dag c_j F_n(U)) = sum_r (F_n * c_i^dag c_j)[r, r]
        acc = zero(ComplexF64)
        for (c, mc) in enumerate(masks)
            # Apply c_i^dag c_j |mc>
            if ((mc >> (j - 1)) & 1) == 0
                continue
            end
            m_mid = xor(mc, 1 << (j - 1))
            if ((m_mid >> (i - 1)) & 1) == 1
                continue
            end
            mr = m_mid | (1 << (i - 1))
            r = index_of[mr]
            sgn = Opath.Core._single_exc_phase(mc, j, i)
            acc += sgn * F_n[c, r]
        end
        G[j, i] = acc / e_n
    end
    return e_n, G
end

# Exact full Hilbert-space Hubbard-Holstein ED for 2 sites (M=2) with boson cutoff n_cut.
function _exact_2site_hubbard_holstein(
    t::Float64,
    U::Float64,
    omega::Float64,
    g::Float64,
    beta::Float64,
    n_up::Int,
    n_dn::Int;
    n_cut::Int=12,
    pair_form_factors=nothing,
)
    M = 2
    up_masks = Opath.Core._enumerate_bitmasks(M, n_up)
    dn_masks = Opath.Core._enumerate_bitmasks(M, n_dn)
    el_states = [(mu, md) for md in dn_masks for mu in up_masks]
    n_el = length(el_states)
    el_idx = Dict{Tuple{Int,Int},Int}(st => k for (k, st) in enumerate(el_states))

    # Build electronic operators in el basis
    H_el = zeros(Float64, n_el, n_el)
    n1_op = zeros(Float64, n_el)
    n2_op = zeros(Float64, n_el)
    P_mats = [zeros(Float64, n_el, n_el) for _ in 1:M, _ in 1:M]
    N_mats = [zeros(Float64, n_el, n_el) for _ in 1:M, _ in 1:M]
    S_pair_el = zeros(Float64, n_el, n_el)
    S_cdw_el = zeros(Float64, n_el)

    for (col, (mu, md)) in enumerate(el_states)
        u_vec = [(mu >> (i - 1)) & 1 for i in 1:M]
        d_vec = [(md >> (i - 1)) & 1 for i in 1:M]
        n1_op[col] = Float64(u_vec[1] + d_vec[1])
        n2_op[col] = Float64(u_vec[2] + d_vec[2])
        H_el[col, col] += U * (u_vec[1] * d_vec[1] + u_vec[2] * d_vec[2])

        # Hopping (-t) for up and down
        for s_spin in (1, 2)
            for (src, dst) in ((1, 2), (2, 1))
                m_cur = s_spin == 1 ? mu : md
                if ((m_cur >> (src - 1)) & 1) == 1 && ((m_cur >> (dst - 1)) & 1) == 0
                    m_new = xor(m_cur, (1 << (src - 1)) | (1 << (dst - 1)))
                    sgn = Opath.Core._single_exc_phase(m_cur, src, dst)
                    row = s_spin == 1 ? el_idx[(m_new, md)] : el_idx[(mu, m_new)]
                    H_el[row, col] += -t * sgn
                end
            end
        end

        # S_cdw diagonal
        ni = [n1_op[col], n2_op[col]]
        scdw = 0.0
        for i in 1:M, j in 1:M
            val = ni[i] * ni[j]
            N_mats[i, j][col, col] = val
            scdw += (isodd(i - j) ? -val : val)
        end
        S_cdw_el[col] = scdw / M

        # S_pair = (1/M) sum_{i,j} c_{i,up}^dag c_{i,dn}^dag c_{j,dn} c_{j,up}
        for j in 1:M
            if u_vec[j] == 1 && d_vec[j] == 1
                mu_mid = xor(mu, UInt64(1) << (j - 1))
                md_mid = xor(md, UInt64(1) << (j - 1))
                s_ann_u = _jw_sign(mu, j)
                s_ann_d = _jw_sign(md, j)
                for i in 1:M
                    if ((mu_mid >> (i - 1)) & 1) == 0 && ((md_mid >> (i - 1)) & 1) == 0
                        mu_f = mu_mid | (UInt64(1) << (i - 1))
                        md_f = md_mid | (UInt64(1) << (i - 1))
                        s_cr_u = _jw_sign(mu_f, i)
                        s_cr_d = _jw_sign(md_f, i)
                        row = el_idx[(mu_f, md_f)]
                        amp = s_ann_u * s_cr_u * s_ann_d * s_cr_d
                        P_mats[i, j][row, col] += amp
                        S_pair_el[row, col] += amp / M
                    end
                end
            end
        end
    end

    # Phonon Hilbert space: (0..n_cut)^2
    n_b = n_cut + 1
    x_1 = zeros(Float64, n_b, n_b)
    n_1 = zeros(Float64, n_b, n_b)
    for m in 0:n_cut
        n_1[m + 1, m + 1] = Float64(m)
        if m + 1 <= n_cut
            v = sqrt(Float64(m + 1))
            x_1[m + 1, m + 2] = v
            x_1[m + 2, m + 1] = v
        end
    end
    I_b = Matrix{Float64}(I, n_b, n_b)
    I_el = Matrix{Float64}(I, n_el, n_el)
    I_ph = Matrix{Float64}(I, n_b * n_b, n_b * n_b)

    H_ph = omega .* (kron(I_b, n_1) .+ kron(n_1, I_b))
    X_1 = kron(I_b, x_1)
    X_2 = kron(x_1, I_b)

    H_tot = kron(I_b * I_b === I_b ? I_ph : I_ph, H_el) .+
            kron(H_ph, I_el) .+
            g .* (kron(X_1, diagm(0 => n1_op)) .+ kron(X_2, diagm(0 => n2_op)))

    F = eigen(Symmetric(H_tot))
    E0 = F.values[1]
    gaps = beta .* (F.values .- E0)
    w = exp.(-gaps)
    Z_shift = sum(w)
    probs = w ./ Z_shift

    energy = dot(probs, F.values)
    free_energy = E0 - log(Z_shift) / beta
    logZ = -beta * free_energy

    V = F.vectors
    # Thermal expectation of electron-only operator A_el: Tr(rho * (I_ph kron A_el))
    function ev_el(A_el)
        O_tot = kron(I_ph, A_el)
        # diag(V' * O_tot * V)
        OV = O_tot * V
        d = vec(sum(V .* OV; dims=1))
        return dot(probs, d)
    end

    S_pair = ev_el(S_pair_el)
    S_cdw = ev_el(diagm(0 => S_cdw_el))

    ff_vals = Float64[]
    if pair_form_factors !== nothing
        for Delta in pair_form_factors
            Op = zeros(Float64, n_el, n_el)
            for (col, (mu, md)) in enumerate(el_states)
                for a in 1:M, b in 1:M, c in 1:M, d in 1:M
                    coeff = Delta[a, b] * conj(Delta[c, d])
                    iszero(coeff) && continue
                    ((mu >> (c - 1)) & 1) == 1 && ((md >> (d - 1)) & 1) == 1 || continue
                    mu_m = xor(mu, UInt64(1) << (c - 1))
                    md_m = xor(md, UInt64(1) << (d - 1))
                    ((mu_m >> (a - 1)) & 1) == 0 && ((md_m >> (b - 1)) & 1) == 0 || continue
                    mu_f = mu_m | (UInt64(1) << (a - 1))
                    md_f = md_m | (UInt64(1) << (b - 1))
                    amp = _jw_sign(mu, c) * _jw_sign(mu_f, a) *
                          _jw_sign(md, d) * _jw_sign(md_f, b)
                    row = el_idx[(mu_f, md_f)]
                    Op[row, col] += real(coeff) * amp
                end
            end
            push!(ff_vals, ev_el(Op))
        end
    end

    return (; energy, free_energy, logZ, S_pair, S_cdw, form_factor_pair=ff_vals)
end
