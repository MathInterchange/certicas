# Candidate-only numerical evaluation of Appell F1 on a bounded part of its
# principal branch. The frozen workload supplies its own integrand and judge.
# Series and transformation: DLMF 16.13.1 and 16.16.8.
function candidate_appell_f1(a0, b10, b20, c0, u0, v0)
    all(z -> isreal(z) && isfinite(real(z)) && abs(real(z)) <= 64,
        (a0, b10, b20, c0)) || error("Appell parameters outside the real evaluation budget")
    real(c0) <= 0 && isinteger(real(c0)) && error("Appell denominator parameter is a pole")
    for z in (u0, v0)
        isfinite(z) && abs(z) <= 64 || error("Appell argument outside the evaluation budget")
        isreal(z) && real(z) >= 1 && error("Appell argument on the principal branch cut")
    end
    return setprecision(256) do
        a, b1, b2, c = BigFloat.(real.((a0,b10,b20,c0)))
        u, v = Complex{BigFloat}.((u0,v0))
        U, V = u/(u-1), v/(v-1)
        scale = one(u)
        if max(abs(U),abs(V)) < max(abs(u),abs(v))
            # Change t to 1-t in the Euler integral; the identity extends
            # analytically in a, including the negative half-integer cases.
            scale = (1-u)^(-b1) * (1-v)^(-b2)
            a, u, v = c-a, U, V
        end
        rho = max(abs(u),abs(v))
        rho <= big"0.9" || error("Appell series outside the bounded convergence discs")
        B = abs(b1)+abs(b2)
        prev, term = zero(u), one(u)
        ratio = one(a)    # (a)_n / (c)_n
        total = one(u)
        bound = one(a)    # |ratio| * (B)_n * rho^n / n!
        for n in 0:2047
            ratio *= (a+n)/(c+n)
            next = (((n+b1)*u+(n+b2)*v)*term-(n-1+b1+b2)*u*v*prev)/(n+1)
            prev, term = term, next
            total += ratio*term
            bound *= abs((a+n)/(c+n)) * ((B+n)/(n+1)) * rho
            j = n+1
            # The absolute binomial series bounds every diagonal coefficient
            # by (B)_j rho^j / j!. For all subsequent j the ratio bound below
            # decreases, so a geometric tail bounds the full remaining sum.
            if j > abs(c)
                r = rho*(j+abs(a))/(j-abs(c))*(j+max(B,1))/(j+1)
                if r < 1 && abs(scale)*bound*r/(1-r) <= big"1e-38"
                    value = ComplexF64(scale*total)
                    isfinite(value) || error("Nonfinite Appell value")
                    return value
                end
            end
        end
        error("Appell series exhausted its degree budget")
    end
end
