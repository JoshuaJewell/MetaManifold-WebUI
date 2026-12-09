# SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk>
# SPDX-License-Identifier: AGPL-3.0-or-later

using Test, TOML, SHA, CSV, DataFrames
using MetaManifold.Differential

@testset "Native adapter against stored independent R reference values" begin
    dir = joinpath(@__DIR__, "..", "fixtures", "native_da")
    meta = TOML.parsefile(joinpath(dir,"reference.toml"))
    @test meta["schema_version"] == 1
    @test meta["R"] == "4.5.0"
    @test meta["ALDEx2"] == "1.42.0"
    @test meta["ANCOMBC"] == "2.12.0"
    for (file, digest) in meta["files"]
        @test bytes2hex(open(sha256,joinpath(dir,file))) == digest
    end
    table = CSV.read(joinpath(dir,"counts.tsv"),DataFrame; delim='\t')
    labels = CSV.read(joinpath(dir,"groups.tsv"),DataFrame; delim='\t')
    @test table.sample == labels.sample
    counts = Matrix{Int}(table[:,2:end])
    taxa = names(table)[2:end]
    samples = String.(table.sample)
    groups = String.(labels.group)
    ref = meta["reference"]; contrast = meta["contrast"]
    config = DifferentialConfig(; method="aldex2", mc_samples=meta["mc_samples"],seed=meta["native_seed"])
    actual = differential_abundance(counts,samples,taxa,groups; reference=ref,contrast,config)
    @test actual isa Dict
    r1 = CSV.read(joinpath(dir,"aldex2-repaired-seed1.tsv"),DataFrame; delim='\t')
    r2 = CSV.read(joinpath(dir,"aldex2-repaired-seed2.tsv"),DataFrame; delim='\t')
    @test r1.feature == r2.feature == taxa
    rows = Dict(row["taxon"]=>row for row in actual["rows"])
    columns = ("effect"=>"aldex_effect","pvalue"=>"pvalue","qvalue"=>"padj",
        "wi_pvalue"=>"wilcoxon_pvalue","wi_qvalue"=>"wilcoxon_padj",
        "diff_btw"=>"estimate","diff_win"=>"aldex_diff_within","rab_all"=>"aldex_abundance")
    for (reference_column,result_column) in columns
        expected = r1[!,reference_column]
        spread = maximum(abs.(r2[!,reference_column].-expected))
        bound = meta["mc_slack"]*spread + meta["aldex_floor"][reference_column]
        gap = maximum(abs.([rows[t][result_column] for t in taxa].-expected))
        println("ALDEx2 ",reference_column,": native/R gap=",gap,
            "; R seed-to-seed spread=",spread,"; predeclared bound=",bound)
        @test gap <= bound
    end
    @test all(row["log2_fold_change"] === nothing for row in values(rows))

    config = DifferentialConfig(; method="ancombc",experimental_ancombc=true)
    actual = differential_abundance(counts,samples,taxa,groups; reference=ref,contrast,config)
    @test actual isa Dict
    reference = CSV.read(joinpath(dir,"ancombc-repaired.tsv"),DataFrame; delim='\t')
    rows = Dict(row["taxon"]=>row for row in actual["rows"])
    gaps = Dict(column=>0.0 for column in ("effect","se","pvalue","qvalue"))
    for r in eachrow(reference)
        row = rows[r.feature]
        if r.status == "tested"
            @test row["status"] == "ok"
            for (column,key) in ((:effect,"estimate"),(:se,"standard_error"),(:pvalue,"pvalue"),(:qvalue,"padj"))
                gap = abs(row[key]-r[column])
                gaps[String(column)] = max(gaps[String(column)],gap)
                @test gap <= meta["ancom_tolerance"][String(column)]
            end
            @test abs(row["log2_fold_change"]-r.effect/log(2)) <= meta["ancom_tolerance"]["effect"]/log(2)
            @test row["statistic"] ≈ row["estimate"]/row["standard_error"]
        else
            @test row["status"] == "structural_zero"
            @test isnothing(row["pvalue"]) && isnothing(row["padj"])
        end
    end
    @test actual["config"]["experimental_ancombc"] === true
    @test occursin("19 of 29",only(actual["diagnostics"]["warnings"]))
    for column in sort(collect(keys(gaps)))
        println("ANCOM-BC ",column,": native/R gap=",gaps[column],
            "; predeclared bound=",meta["ancom_tolerance"][column])
    end
end
