function _log_dp_elem_sym(log_lams::Vector{ComplexF64}, M::Int)
    dp = fill(ComplexF64(-Inf, 0.0), M + 1)
    dp[1] = zero(ComplexF64)
    @inbounds for j in 1:M
        lj = log_lams[j]
        for k in j:-1:1
            a = dp[k + 1]
            b = dp[k] + lj
            if real(a) == -Inf
                dp[k + 1] = b
            elseif real(b) == -Inf
                dp[k + 1] = a
            elseif real(a) >= real(b)
                dp[k + 1] = a + log1p(exp(b - a))
            else
                dp[k + 1] = b + log1p(exp(a - b))
            end
        end
    end
    return dp
end

function _contour_scale_radius(U::Matrix{ComplexF64})
    vals = eigvals(U)
    pos_abs = filter(>(1.0e-12), abs.(vals))
    scale = isempty(pos_abs) ? 1.0 : exp(mean(log.(pos_abs)))
    return inv(clamp(scale, 1.0e-6, 1.0e6))
end

function _canonical_rdm_contour(U::Matrix{ComplexF64}, n::Int)
    M = size(U, 1)
    e_vec = Opath.Core.lrfep_hessenberg_elem_sym(U)
    e_n = e_vec[n + 1]
    n == 0 && return (; e_n=ComplexF64(1.0), G=zeros(ComplexF64, M, M))
    n == M && return (; e_n, G=Matrix{ComplexF64}(I, M, M))

    r = _contour_scale_radius(U)
    N_pts = M + 1
    eG_sum = zeros(ComplexF64, M, M)
    I_M = Matrix{ComplexF64}(I, M, M)

    for m in 0:(N_pts - 1)
        theta = 2.0 * Float64(pi) * m / N_pts
        z = r * cis(theta)
        A = I_M + z .* U
        detA = det(A)
        term = detA * (I_M - inv(A))
        eG_sum .+= (z^(-n)) .* term
    end
    eG_sum ./= N_pts
    return (; e_n, G=eG_sum ./ e_n)
end

function _canonical_same_spin_nn(U::Matrix{ComplexF64}, n::Int, e_n::ComplexF64, G_n::Matrix{ComplexF64})
    M = size(U, 1)
    n == 0 && return zeros(ComplexF64, M, M)
    n == 1 && return diagm(0 => diag(G_n))
    n == M && return ones(ComplexF64, M, M)

    r = _contour_scale_radius(U)
    N_pts = M + 1
    I_M = Matrix{ComplexF64}(I, M, M)
    eN_sum = zeros(ComplexF64, M, M)

    for m in 0:(N_pts - 1)
        theta = 2.0 * Float64(pi) * m / N_pts
        z = r * cis(theta)
        A = I_M + z .* U
        detA = det(A)
        Gm = I_M - inv(A)
        z_pow = z^(-n)
        @inbounds for j in 1:M, i in 1:M
            d_ij = i == j ? 1.0 : 0.0
            val = Gm[i, i] * Gm[j, j] + Gm[j, i] * (d_ij - Gm[i, j])
            eN_sum[i, j] += z_pow * detA * val
        end
    end
    eN_sum ./= N_pts
    return eN_sum ./ e_n
end

"""
    canonical_one_rdm(U::AbstractMatrix{<:Number}, n::Int) -> (; e_n, G)

Compute the exact canonical-ensemble one-body reduced density matrix
`G[j, i] = <c_i^dag c_j>_{U, n}` for an `M x M` single-particle propagator `U`
at fixed fermion number `0 <= n <= M`, alongside `e_n = Tr_n[F_n(U)]`.
Convention: `sum_i G[i, i] == n`.
"""
function canonical_one_rdm(U::AbstractMatrix{<:Number}, n::Int)
    M1, M2 = size(U)
    M1 == M2 && M1 >= 1 || throw(DimensionMismatch("propagator U must be nonempty and square"))
    0 <= n <= M1 || throw(ArgumentError("particle count n=$n must satisfy 0 <= n <= $M1"))
    Uc = Matrix{ComplexF64}(U)
    e_vec = Opath.Core.lrfep_hessenberg_elem_sym(Uc)
    e_n = e_vec[n + 1]
    n == 0 && return (; e_n=ComplexF64(1.0), G=zeros(ComplexF64, M1, M1))
    n == M1 && return (; e_n, G=Matrix{ComplexF64}(I, M1, M1))

    F = eigen(Uc)
    V = F.vectors
    lam = F.values
    sv = svdvals(V)
    if isempty(sv) || sv[end] <= 1.0e-9 * sv[1] || !isfinite(e_n) || iszero(e_n)
        return _canonical_rdm_contour(Uc, n)
    end

    nonzero_idx = findall(x -> abs(x) > 1.0e-300, lam)
    M_nz = length(nonzero_idx)
    if M_nz < n
        return (; e_n, G=zeros(ComplexF64, M1, M1))
    end
    d = zeros(ComplexF64, M1)
    log_lams = ComplexF64[log(lam[i]) for i in nonzero_idx]
    dp_full = _log_dp_elem_sym(log_lams, M_nz)
    log_en = dp_full[n + 1]
    isfinite(real(log_en)) || return _canonical_rdm_contour(Uc, n)

    for (pos, orig_i) in enumerate(nonzero_idx)
        li = log_lams[pos]
        dp_j = fill(ComplexF64(-Inf, 0.0), n)
        dp_j[1] = zero(ComplexF64)
        @inbounds for p2 in 1:M_nz
            p2 == pos && continue
            l2 = log_lams[p2]
            for k in min(n - 1, p2):-1:1
                a = dp_j[k + 1]
                b = dp_j[k] + l2
                if real(a) == -Inf
                    dp_j[k + 1] = b
                elseif real(b) == -Inf
                    dp_j[k + 1] = a
                elseif real(a) >= real(b)
                    dp_j[k + 1] = a + log1p(exp(b - a))
                else
                    dp_j[k + 1] = b + log1p(exp(a - b))
                end
            end
        end
        log_num = li + dp_j[n]
        d[orig_i] = real(log_num) == -Inf ? zero(ComplexF64) : exp(log_num - log_en)
    end

    G = (V * Diagonal(d)) / V
    all(isfinite, G) || return _canonical_rdm_contour(Uc, n)
    return (; e_n, G)
end
