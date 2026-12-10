# SPDX-License-Identifier: MPL-2.0
# SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk>
#
# Catalogue item: exact Fisher 2x2 test. Exact rational p-values only; no
# floating-point approximation is reported by this module.
module ExactTests

export fisher_exact_2x2, FisherExactResult

"""
    FisherExactResult

Result of an exact Fisher 2x2 test. `p_value` is an exact
`Rational{BigInt}`; nothing here is a floating-point approximation.
"""
struct FisherExactResult
    table::Matrix{BigInt}
    p_value::Rational{BigInt}
    alternative::Symbol
end

function _binom(n::Integer, k::Integer)::BigInt
    (k < 0 || k > n) && return big(0)
    k = min(k, n - k)
    acc = big(1)
    for i in 1:k
        acc = acc * (n - k + i) ÷ i
    end
    acc
end

"""
    fisher_exact_2x2(a, b, c, d; alternative=:two_sided) -> FisherExactResult

Exact Fisher test on the 2x2 table `[[a b] [c d]]`. The two-sided p-value is
the exact hypergeometric tail sum: all tables with the same margins whose
probability does not exceed the observed table's, matching the convention of
R's `fisher.test` (two-sided). Computed in exact integer arithmetic.
"""
function fisher_exact_2x2(a::Integer, b::Integer, c::Integer, d::Integer;
        alternative::Symbol=:two_sided)::FisherExactResult
    alternative in (:two_sided, :greater, :less) ||
        throw(ArgumentError("alternative must be :two_sided, :greater or :less"))
    vals = BigInt[a, b, c, d]
    any(v -> v < 0, vals) && throw(ArgumentError("table entries must be non-negative"))
    r1, r2 = a + b, c + d
    c1, c2 = a + c, b + d
    n = r1 + r2
    lo = max(0, r1 - c2)
    hi = min(r1, c1)
    # Unnormalised hypergeometric weights: w(x) = C(c1, x) * C(c2, r1 - x).
    w(x::Int) = _binom(c1, x) * _binom(c2, r1 - x)
    denom = _binom(n, r1)
    if alternative === :two_sided
        wobs = w(Int(a))
        numer = sum(w(x) for x in lo:hi if w(x) <= wobs)
    elseif alternative === :greater
        numer = sum(w(x) for x in Int(a):hi)
    else
        numer = sum(w(x) for x in lo:Int(a))
    end
    FisherExactResult(BigInt[a b; c d], numer // denom, alternative)
end

end
