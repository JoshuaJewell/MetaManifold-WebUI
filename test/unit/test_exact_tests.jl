# SPDX-License-Identifier: MPL-2.0
# SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk>

using Test
using MetaManifold.ExactTests

# Known-answer fixtures: exact two-sided p-values for ten 2x2 tables. Each
# value is the exact hypergeometric tail sum (R's fisher.test convention),
# cross-checked against R 4.5.0 `fisher.test` to 17 printed digits. The
# fixtures are committed; no external interpreter is needed at run time.
const FISHER_KNOWN_ANSWERS = [
    ((3, 1, 1, 3),       17 // 35),
    ((5, 0, 0, 5),       1 // 126),
    ((2, 7, 8, 2),       1063 // 46189),
    ((10, 4, 6, 8),      28066 // 111435),
    ((0, 0, 0, 0),       1 // 1),
    ((7, 3, 2, 9),       881 // 29393),
    ((1, 9, 9, 1),       101 // 92378),
    ((12, 5, 4, 11),     564881 // 17678835),
    ((6, 6, 6, 6),       1 // 1),
    ((100, 23, 47, 89),  97519310694364241362675543813994227390790401 //
                          6256599275625403796773630027809152374062853886610747138195),
]

@testset "Fisher 2x2 matches the committed known answers" begin
    for ((a, b, c, d), expected) in FISHER_KNOWN_ANSWERS
        r = fisher_exact_2x2(a, b, c, d)
        @test r.p_value == expected
        @test r.p_value isa Rational{BigInt}
        @test r.alternative == :two_sided
        @test r.table == BigInt[a b; c d]
    end
end

@testset "Fisher 2x2 one-sided alternatives are exact tails" begin
    # Table [[5,0],[0,5]]: greater tail from x=5 is the single extreme table.
    @test fisher_exact_2x2(5, 0, 0, 5; alternative=:greater).p_value == 1 // 252
    @test fisher_exact_2x2(5, 0, 0, 5; alternative=:less).p_value == 1 // 1
    # Degenerate all-zero table: every alternative gives p = 1.
    for alt in (:two_sided, :greater, :less)
        @test fisher_exact_2x2(0, 0, 0, 0; alternative=alt).p_value == 1
    end
end

@testset "Fisher 2x2 rejects invalid input" begin
    @test_throws ArgumentError fisher_exact_2x2(-1, 0, 0, 5)
    @test_throws ArgumentError fisher_exact_2x2(1, 2, 3, 4; alternative=:both)
end
