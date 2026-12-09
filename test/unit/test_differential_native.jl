# SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk>
# SPDX-License-Identifier: AGPL-3.0-or-later

# These tests load the real declared dependency; there are no backend substitutes
# or package-availability skips. R-derived fixtures are checked separately.
using MetaManifold, Test, JSON3, Random
import CompositionalDA
using MetaManifold.Differential

@testset "Native configuration boundaries" begin
    rng = MersenneTwister(23)
    SV = MetaManifold.Server
    for _ in 1:256
        mc = rand(rng, -128:4352)
        seed = rand(rng, (-1, 0, 1, 17, Int64(typemax(Int32)), Int64(typemax(Int32))+1))
        @test isnothing(SV._config_value_error("analysis.differential.mc_samples", mc)) == (2 <= mc <= 4096)
        @test isnothing(SV._config_value_error("analysis.differential.seed", seed)) == (0 <= seed <= typemax(Int32))
        if 2 <= mc <= 4096 && 0 <= seed <= typemax(Int32)
            config = DifferentialConfig(; method="aldex2", mc_samples=mc, seed)
            @test config.mc_samples == mc && config.seed == seed
        else
            @test_throws ArgumentError DifferentialConfig(; method="aldex2", mc_samples=mc, seed)
        end
    end
    @test_throws ArgumentError DifferentialConfig(; method="ancombc")
    @test DifferentialConfig(; method="ancombc", experimental_ancombc=true).experimental_ancombc
    @test !DifferentialConfig().experimental_ancombc
    for invalid in (0, 1, "true", nothing, [], Dict())
        @test !isnothing(SV._config_value_error("analysis.differential.experimental_ancombc", invalid))
    end
end

@testset "Real all-structural ANCOM-BC result has decisions and an empty test family" begin
    counts = [10 20 0 0; 12 18 0 0; 9 21 0 0; 0 0 30 40; 0 0 29 41; 0 0 32 38]
    taxa = ["z_only_1", "z_only_2", "a_only_1", "a_only_2"]
    result = differential_abundance(counts, ["s$i" for i in 1:6], taxa,
        ["z", "z", "z", "a", "a", "a"]; reference="z", contrast="a",
        config=DifferentialConfig(; method="ancombc", experimental_ancombc=true))
    @test result isa Dict
    @test result["diagnostics"]["n_tested"] == 0
    @test result["diagnostics"]["n_structural_zero"] == 4
    @test all(row -> row["status"] == "structural_zero", result["rows"])
    for row in result["rows"]
        for key in ("estimate", "log2_fold_change", "standard_error", "statistic", "pvalue", "padj")
            @test row[key] === nothing
        end
        absent = startswith(row["taxon"], "z_") ? "contrast \"a\"" : "reference \"z\""
        @test occursin(absent, row["note"])
    end
end

const NATIVE_COUNTS = [10 20 30 8; 12 21 27 9; 9 18 31 7; 40 19 29 8; 42 20 30 9; 38 22 28 7]
const NATIVE_SAMPLES = ["s$i" for i in 1:6]
const NATIVE_TAXA = ["a", "b", "c", "d"]
const NATIVE_GROUPS = ["z", "z", "z", "a", "a", "a"]

@testset "Real ALDEx2 adapter preserves every statistic and requested direction" begin
    config = DifferentialConfig(; method="aldex2", mc_samples=32, seed=19)
    actual = differential_abundance(NATIVE_COUNTS, NATIVE_SAMPLES, NATIVE_TAXA,
        NATIVE_GROUPS; reference="z", contrast="a", config)
    expected = CompositionalDA.aldex2(NATIVE_COUNTS, NATIVE_TAXA,
        ["0", "0", "0", "1", "1", "1"]; mc_samples=32, seed=19)
    for row in actual["rows"]
        i = findfirst(==(row["taxon"]), expected.table.feature)
        @test row["estimate"] == expected.table.diff_btw[i]
        @test row["pvalue"] == expected.table.pvalue[i]
        @test row["padj"] == expected.table.qvalue[i]
        @test row["log2_fold_change"] === nothing
        @test row["aldex_effect"] == expected.table.effect[i]
        @test row["aldex_diff_within"] == expected.table.diff_win[i]
        @test row["aldex_abundance"] == expected.table.rab_all[i]
        @test row["wilcoxon_pvalue"] == expected.table.wi_pvalue[i]
        @test row["wilcoxon_padj"] == expected.table.wi_qvalue[i]
    end
    @test actual["config"]["seed"] == 19
    @test actual["groups"]["reference"] == "z"
    @test actual["groups"]["contrast"] == "a"
    @test actual["diagnostics"]["native_method"]["package"] == "CompositionalDA"
    @test actual == differential_abundance(NATIVE_COUNTS, NATIVE_SAMPLES, NATIVE_TAXA,
        NATIVE_GROUPS; reference="z", contrast="a", config)
    @test isempty(actual["size_factors"])
    for T in (BigInt, Float64)
        oversized = T.(NATIVE_COUNTS)
        oversized[1, 1] = T(big(typemax(Int)) + 1)
        @test_throws ArgumentError differential_abundance(oversized, NATIVE_SAMPLES,
            NATIVE_TAXA, NATIVE_GROUPS; reference="z", contrast="a", config)
    end
end

@testset "Real ANCOM-BC adapter preserves units, decisions and experimental provenance" begin
    rng = MersenneTwister(2026)
    counts = round.(Int, permutedims(collect(range(1000, 5000; length=40))) .*
        exp.(0.25 .* randn(rng, 20, 40)))
    counts[11:20, 1:3] .*= 8
    counts[11:20, 4:5] .= max.(1, counts[11:20, 4:5] .÷ 4)
    counts = hcat(counts, vcat(zeros(Int, 10), fill(200, 10)),
        vcat(fill(200, 10), zeros(Int, 10)), zeros(Int, 20))
    taxa = vcat(["f$j" for j in 1:40], ["structural", "opposite", "all_zero"])
    groups = vcat(fill("z", 10), fill("a", 10))
    actual = differential_abundance(counts, ["s$i" for i in 1:20], taxa, groups;
        reference="z", contrast="a",
        config=DifferentialConfig(; method="ancombc", experimental_ancombc=true))
    expected = CompositionalDA.ancombc(counts, taxa, vcat(fill("0", 10), fill("1", 10));
        prevalence=0.0, structural_zeros=true)
    by_taxon = Dict(row["taxon"] => row for row in actual["rows"])
    for i in 1:40
        row = by_taxon[taxa[i]]
        @test row["estimate"] == expected.table.effect[i]
        @test row["log2_fold_change"] == expected.table.effect[i] / log(2)
        @test row["standard_error"] == expected.table.se[i]
        @test row["padj"] == expected.table.qvalue[i]
    end
    @test by_taxon["structural"]["status"] == "structural_zero"
    @test by_taxon["structural"]["pvalue"] === nothing
    @test by_taxon["structural"]["padj"] === nothing
    @test by_taxon["structural"]["note"] ==
        "structural absence in reference \"z\"; presence/absence decision, no numerical p-value"
    @test by_taxon["opposite"]["note"] ==
        "structural absence in contrast \"a\"; presence/absence decision, no numerical p-value"
    @test by_taxon["structural"]["prevalence"] == by_taxon["opposite"]["prevalence"]
    for taxon in ("structural", "opposite"), key in
            ("estimate", "log2_fold_change", "standard_error", "statistic", "pvalue", "padj")
        @test by_taxon[taxon][key] === nothing
    end
    reversed = differential_abundance(counts, ["s$i" for i in 1:20], taxa, groups;
        reference="a", contrast="z",
        config=DifferentialConfig(; method="ancombc", experimental_ancombc=true))
    reversed_rows = Dict(row["taxon"] => row for row in reversed["rows"])
    @test reversed_rows["structural"]["note"] ==
        "structural absence in contrast \"z\"; presence/absence decision, no numerical p-value"
    @test reversed_rows["opposite"]["note"] ==
        "structural absence in reference \"a\"; presence/absence decision, no numerical p-value"
    @test by_taxon["all_zero"]["status"] == "filtered"
    @test actual["diagnostics"]["n_tested"] == 40
    @test actual["config"]["experimental_ancombc"] === true
    @test occursin("19 of 29", only(actual["diagnostics"]["warnings"]))
    @test occursin("FDR calibration", actual["method"])
    # A real estimator refusal remains an explicit data outcome, not an empty
    # successful table, a replacement method, or made-up numerical tests.
    refused = differential_abundance(fill(1, 6, 4), NATIVE_SAMPLES, NATIVE_TAXA,
        NATIVE_GROUPS; reference="z", contrast="a",
        config=DifferentialConfig(; method="ancombc", experimental_ancombc=true))
    @test refused isa NoTaxonFitted
end
