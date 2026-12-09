# SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk>
# SPDX-License-Identifier: MPL-2.0

# Run in CompositionalDA's test/oracle environment, never as an application
# dependency installer. Expected numbers below come from R, not the native fits.
using CompositionalDA, DataFrames, RCall, Downloads, SHA, TOML, DelimitedFiles

const ROOT = dirname(dirname(pathof(CompositionalDA)))
include(joinpath(ROOT, "test", "oracle", "datasets.jl"))
const OUT = joinpath(@__DIR__, "..", "fixtures", "native_da")
const ALDEX_REPAIR = "c1217796f551373cfd942d5e272cd56e05ce77a9"
const ANCOM_REPAIR = "6d094731ed85e9b0458053ad3510e9bdc238e152"
const MC = 512

function save_table(name, table)
    open(joinpath(OUT, name), "w") do io
        println(io, join(names(table), '\t'))
        for row in eachrow(table)
            println(io, join(string.(Tuple(row)), '\t'))
        end
    end
end

function main()
    VERSION == v"1.12.5" || error("use the application's pinned Julia 1.12.5")
    rversion = rcopy(String, R"as.character(getRversion())")
    aldex_version = rcopy(String, R"as.character(packageVersion('ALDEx2'))")
    ancom_version = rcopy(String, R"as.character(packageVersion('ANCOMBC'))")
    rversion == "4.5.0" || error("expected R 4.5.0, got $rversion")
    aldex_version == "1.42.0" || error("expected ALDEx2 1.42.0")
    ancom_version == "2.12.0" || error("expected ANCOMBC 2.12.0")
    mkpath(OUT)
    counts, features, groups, _ = mock_dataset(; seed=2026)
    samples = ["s$i" for i in axes(counts, 1)]
    canonical = [g == "a" ? "0" : "1" for g in groups]
    # Reverse lexical order in the UI tests the requested contrast direction.
    labels = [g == "a" ? "z" : "a" for g in groups]
    save_table("counts.tsv", DataFrame(hcat(samples, counts), vcat("sample", features)))
    save_table("groups.tsv", DataFrame(sample=samples, group=labels))
    save_table("aldex2-pristine-seed1.tsv",
        aldex2_reference(counts, features, canonical; mc_samples=MC, seed=1).table)
    save_table("ancombc-pristine.tsv",
        ancombc_reference(counts, features, canonical;
            prevalence=0.0, structural_zeros=true, conserve=true).table)

    sources = Dict{String,Any}()
    mktempdir() do dir
        for file in ("stats.fast.R", "clr_ttest.r")
            url = "https://raw.githubusercontent.com/hyperpolymath/ALDEx_bioc/$ALDEX_REPAIR/R/$file"
            path = Downloads.download(url, joinpath(dir, file))
            sources[file] = Dict("url"=>url, "sha256"=>bytes2hex(open(sha256, path)))
        end
        repair_dir = dir
        @rput repair_dir
        R"""
        repair_environment <- new.env(parent=asNamespace("ALDEx2"))
        sys.source(file.path(repair_dir,"stats.fast.R"), envir=repair_environment)
        sys.source(file.path(repair_dir,"clr_ttest.r"), envir=repair_environment)
        for(symbol in c("t.fast","wilcox.fast","aldex.ttest"))
          assignInNamespace(symbol,repair_environment[[symbol]],ns="ALDEx2")
        """
        for seed in (1, 2)
            save_table("aldex2-repaired-seed$seed.tsv",
                aldex2_reference(counts, features, canonical; mc_samples=MC, seed).table)
        end
        url = "https://raw.githubusercontent.com/hyperpolymath/ANCOMBC/$ANCOM_REPAIR/R/ancombc_bias_correct.R"
        path = Downloads.download(url, joinpath(dir, "ancombc_bias_correct.R"))
        sources["ancombc_bias_correct.R"] = Dict("url"=>url, "sha256"=>bytes2hex(open(sha256, path)))
        estimator_source = path
        @rput estimator_source
        R"""
        estimator_environment <- new.env(parent=asNamespace("ANCOMBC"))
        sys.source(estimator_source,envir=estimator_environment)
        assignInNamespace(".bias_em",estimator_environment$.bias_em,ns="ANCOMBC")
        """
        save_table("ancombc-repaired.tsv",
            ancombc_reference(counts, features, canonical;
                prevalence=0.0, structural_zeros=true, conserve=true).table)
    end
    files = Dict(name=>bytes2hex(open(sha256,joinpath(OUT,name)))
        for name in readdir(OUT) if endswith(name,".tsv"))
    metadata = Dict("schema_version"=>1, "julia"=>string(VERSION), "R"=>rversion,
        "ALDEx2"=>aldex_version, "ANCOMBC"=>ancom_version,
        "dataset"=>"CompositionalDA mock_dataset(seed=2026); synthetic counts, 20 samples/40 taxa",
        "reference"=>"z", "contrast"=>"a", "mc_samples"=>MC,
        "native_seed"=>1, "R_seeds"=>[1,2], "mc_slack"=>2.0,
        "qualification"=>"Pinned repaired references; pristine outputs also preserved. Not a calibration/FDR guarantee.",
        "aldex_floor"=>Dict("effect"=>0.05,"pvalue"=>0.01,"qvalue"=>0.01,
            "wi_pvalue"=>0.01,"wi_qvalue"=>0.01,"diff_btw"=>0.05,"diff_win"=>0.05,"rab_all"=>0.05),
        "ancom_tolerance"=>Dict("effect"=>0.05,"se"=>0.02,"pvalue"=>0.02,"qvalue"=>0.02),
        "sources"=>sources, "files"=>files)
    open(joinpath(OUT,"reference.toml"),"w") do io
        TOML.print(io,metadata; sorted=true)
    end
    write(joinpath(OUT,"R-session.txt"),rcopy(String,R"paste(capture.output(sessionInfo()),collapse='\n')")*"\n")
    println("Saved independent R reference fixtures to ", OUT)
end

main()
