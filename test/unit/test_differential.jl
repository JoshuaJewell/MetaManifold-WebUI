# SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
# SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk>
# SPDX-License-Identifier: AGPL-3.0-or-later

# Differential abundance: Benjamini-Hochberg, TSS/RLE size factors, input
# validation, the negative-binomial fit checked against a direct MASS::glm.nb
# call, and clr_welch checked against direct zCompositions::cmultRepl and Welch
# t.test calls. Tests needing R, MASS or zCompositions skip loudly when absent.

using MetaManifold
using MetaManifold.Differential
using RCall
using Test
using DuckDB, DBInterface, JSON3

"""
    _r_has(pkg) -> Bool

Whether the embedded R session starts and can load `pkg`. Probed directly,
not through `Server.r_available`, which also requires vegan.
"""
function _r_has(pkg::AbstractString)
    try
        rcopy(RCall.reval("requireNamespace('$pkg', quietly = TRUE)"))
    catch
        false
    end
end

const HAVE_R = _r_has("stats")
const HAVE_MASS = HAVE_R && _r_has("MASS")
HAVE_MASS || @info "R or MASS unavailable - the negative-binomial fit tests are SKIPPED"
const HAVE_ZCOMP = HAVE_R && _r_has("zCompositions")
HAVE_ZCOMP || @info "R or zCompositions unavailable - the clr_welch tests are SKIPPED"
const HAVE_GLMGAMPOI = HAVE_MASS && _r_has("glmGamPoi")

# Issue #37's test contract: the direct glmGamPoi comparisons fail, not skip,
# in CI when glmGamPoi is missing. Locally they skip loudly. This guard is the
# first statement of every glmGamPoi-dependent testset.
const _GLMGAMPOI_IN_CI = get(ENV, "CI", "") == "true"
HAVE_GLMGAMPOI || @info (_GLMGAMPOI_IN_CI ?
    "glmGamPoi unavailable IN CI - the shrunken-dispersion tests FAIL" :
    "R, MASS or glmGamPoi unavailable - the shrunken-dispersion fit tests are SKIPPED")

# Rows per run: Up is split over two ASVs so the route must pool them by genus.
const _DA_ROWS = Dict(
    "runA" => [("s1", "Up", [3, 5, 4, 4]), ("s2", "Up", [2, 3, 2, 3]),
               ("s3", "Flat", [30, 25, 35, 28]), ("s4", "Down", [50, 60, 45, 55])],
    "runB" => [("s1", "Up", [20, 30, 20, 30]), ("s2", "Up", [20, 25, 15, 30]),
               ("s3", "Flat", [27, 33, 29, 31]), ("s4", "Down", [6, 4, 9, 5])])

"""
    _da_make_run(root, study, run)

Write `<root>/projects/<study>/<run>/merged/results.duckdb` with four samples
named after the run, plus the data-side run directory the route guards need.
"""
function _da_make_run(root::String, study::String, run::String)
    data_run = joinpath(root, "data", study, run)
    mkpath(data_run)
    samples = ["$(run)_$i" for i in 1:4]
    for s in samples, d in ("R1", "R2")
        touch(joinpath(data_run, "$(s)_$d.fastq.gz"))
    end
    write(joinpath(data_run, "pipeline.yml"), "analysis:\n  exclude_categories: []\n")
    merge_dir = joinpath(root, "projects", study, run, "merged")
    mkpath(merge_dir)
    db = DuckDB.DB(joinpath(merge_dir, "results.duckdb"))
    con = DBInterface.connect(db)
    try
        cols = join(["\"$s\" BIGINT" for s in samples], ", ")
        DBInterface.execute(con, """CREATE TABLE merged ("SeqName" VARCHAR, "sequence" VARCHAR,
                                    "Domain" VARCHAR, "Genus" VARCHAR, $cols)""")
        for (seq, genus, n) in _DA_ROWS[run]
            DBInterface.execute(con, "INSERT INTO merged VALUES ('$seq', 'ACGT', 'Eukaryota', '$genus', $(join(n, ", ")))")
        end
    finally
        DBInterface.close!(con); close(db)
    end
end

"""
    _da_fixture(f)

Run `f()` with the server root pointed at a temporary study `studyD` holding
runs `runA` and `runB`, restoring the previous root afterwards.
"""
function _da_fixture(f::Function)
    SV = MetaManifold.Server
    root = mktempdir()
    old_root = SV.ServerState._root[]
    try
        SV.ServerState.set_root!(root)
        mkpath(joinpath(root, "config"))
        _da_make_run(root, "studyD", "runA")
        _da_make_run(root, "studyD", "runB")
        f()
    finally
        SV.ServerState._root[] = old_root
        rm(root; recursive=true, force=true)
    end
end

"""
    _da_post(study, body) -> HTTP.Response

POST `body` to the study's differential route through Oxygen's in-process router.
"""
function _da_post(study::String, body)
    SV = MetaManifold.Server
    req = SV.HTTP.Request("POST", "/api/v1/studies/$study/analysis/differential",
                          ["Content-Type" => "application/json"], JSON3.write(body))
    SV.Oxygen.internalrequest(req)
end

@testset "Differential abundance" begin

    @testset "BH adjustment: known answers" begin
        @test bh_adjust([0.01, 0.02, 0.03, 0.04]) ≈ fill(0.04, 4)
        @test bh_adjust([0.001, 0.5, 0.5]) ≈ [0.003, 0.5, 0.5]
        # Order of the input is preserved, monotonicity enforced by the step-up.
        @test bh_adjust([0.04, 0.01]) ≈ [0.04, 0.02]
        @test bh_adjust([1.0]) == [1.0]
        @test isempty(bh_adjust(Float64[]))
        @test_throws ArgumentError bh_adjust([0.1, NaN])
        @test_throws ArgumentError bh_adjust([1.4])
        @test_throws ArgumentError bh_adjust([-0.2])
    end

    @testset "BH adjustment: parity with R p.adjust" begin
        if !HAVE_R
            @info "R unavailable - p.adjust parity SKIPPED"
            @test_skip false
        else
            p = [0.001, 0.5, 0.5, 0.02, 0.7, 0.04, 0.0009, 0.31]
            ref = rcopy(R"p.adjust($p, method = 'BH')")
            @test maximum(abs.(bh_adjust(p) .- ref)) < 1e-12
        end
    end

    # samples x taxa
    fixture = [10 20 30; 20 20 60; 40 10 50]
    samples = ["s1", "s2", "s3"]

    @testset "TSS size factors" begin
        f = tss_factors(fixture, samples)
        @test f ≈ [0.711378660898012, 1.185631101496687, 1.185631101496687] rtol=1e-12
        @test exp(sum(log.(f)) / 3) ≈ 1.0
        @test tss_factors(7.5 .* fixture, samples) ≈ f
        e = try tss_factors([1 2; 0 0], ["a", "empty"]); nothing catch err; err end
        @test e isa ScalingRefusal
        @test occursin("empty", sprint(showerror, e))
    end

    @testset "RLE size factors" begin
        f = rle_factors(fixture, samples)
        @test f ≈ [0.683132584572384, 1.285704749170459, 1.13855430762064] rtol=1e-12
        raw = [0.6694329500821695, 1.259921049894873, 1.1157215834702825]
        @test f ./ f[1] ≈ raw ./ raw[1]
        @test exp(sum(log.(f)) / 3) ≈ 1.0
        @test rle_factors(7.5 .* fixture, samples) ≈ f
        doubled = copy(fixture); doubled[2, :] .*= 2
        g = rle_factors(doubled, samples)
        @test (g[2] / g[1]) ≈ 2 * (f[2] / f[1])
        e = try rle_factors([1 2; 0 0], ["a", "b"]); nothing catch err; err end
        @test e isa ScalingRefusal
        @test occursin("geometric mean", sprint(showerror, e))
        @test size_factors(fixture, samples, "rle") == f
        @test_throws ArgumentError size_factors(fixture, samples, "css")
    end

    @testset "Configuration" begin
        @test DifferentialConfig().offset == "tss"
        @test DifferentialConfig().min_prevalence == 0.0
        @test DifferentialConfig("rle", 0.5).offset == "rle"
        @test_throws ArgumentError DifferentialConfig("css")
        @test_throws ArgumentError DifferentialConfig("tss", 1.5)
        @test_throws ArgumentError DifferentialConfig("tss", NaN)
        @test DifferentialConfig().method == "nb_glm"
        @test DifferentialConfig().replacement_delta == 0.65
        @test DifferentialConfig(; method="clr_welch", replacement_delta=0.3).replacement_delta == 0.3
        @test_throws ArgumentError DifferentialConfig(; method="ancombc")
        # The pre-review name, never released, is not accepted.
        @test_throws ArgumentError DifferentialConfig(; method="clr_lm")
        # The dispersion option: glm_nb is the default and keeps nb_glm's
        # per-taxon maximum-likelihood theta; glmGamPoi is the alternative and
        # is a negative-binomial setting only.
        @test DifferentialConfig().dispersion == "glm_nb"
        @test DifferentialConfig(dispersion="glmGamPoi").dispersion == "glmGamPoi"
        @test DifferentialConfig(dispersion="  GLMGAMPOI ").dispersion == "glmGamPoi"
        @test DifferentialConfig(dispersion=" Glm_Nb ").dispersion == "glm_nb"
        @test_throws ArgumentError DifferentialConfig(dispersion="shrinkage")
        @test_throws ArgumentError DifferentialConfig(method="clr_welch", dispersion="glmGamPoi")
        @test DifferentialConfig(method="clr_welch").dispersion == "glm_nb"
        for d in (0, 1, -0.5, NaN)
            @test_throws ArgumentError DifferentialConfig(; method="clr_welch", replacement_delta=d)
        end
    end

    @testset "Input validation" begin
        taxa = ["a", "b", "c"]
        groups = ["A", "A", "B"]
        kw = (reference="A", contrast="B")
        @test_throws ArgumentError validate_counts([1.5 2 3; 1 2 3; 1 2 3], samples, taxa)
        @test_throws ArgumentError validate_counts([-1 2 3; 1 2 3; 1 2 3], samples, taxa)
        msg = try validate_counts([1 2 3; 1 2.5 3; 1 2 3], samples, taxa); "" catch e; e.msg end
        @test occursin("'b'", msg) && occursin("'s2'", msg)
        @test_throws ArgumentError differential_abundance(fixture, samples, taxa, groups;
                                                         reference="A", contrast="A")
        @test_throws ArgumentError differential_abundance(fixture, samples, taxa, ["A", "B", "C"]; kw...)
        @test_throws ArgumentError differential_abundance(fixture, samples, taxa, ["A", "A", "A"]; kw...)
        @test_throws ArgumentError differential_abundance(fixture[1:2, :], samples[1:2], taxa, ["A", "B"]; kw...)
        @test_throws ArgumentError differential_abundance(fixture, samples, String[], groups; kw...)
        @test_throws ArgumentError differential_abundance(Float64.(fixture) .+ 0.5, samples, taxa, groups; kw...)
    end

    # taxa x samples as written, transposed to samples x taxa.
    effect_groups = vcat(fill("A", 12), fill("B", 12))
    effect_samples = ["s$i" for i in 1:24]
    effect_taxa = ["t_up", "t_flat", "t_down"]
    effect = permutedims(Int.(
        [7 17 1 12 10 3 15 14 6 11 15 9 52 18 40 57 25 58 8 43 65 31 47 36;
         32 18 44 6 43 27 39 14 30 49 23 35 14 35 27 49 6 32 44 23 43 30 18 39;
         81 50 22 65 39 71 59 10 45 73 54 31 4 8 8 2 6 1 5 9 1 7 3 6]))

    @testset "Negative-binomial fit recovers an injected effect" begin
        if !HAVE_MASS
            @test_skip false
        else
            res = differential_abundance(effect, effect_samples, effect_taxa, effect_groups;
                                         reference="A", contrast="B")
            byt = Dict(r["taxon"] => r for r in res["rows"])
            @test res["status"] == "ok"
            @test res["diagnostics"]["n_tested"] == 3
            @test res["method"] == "Negative-binomial GLM per taxon (MASS::glm.nb, log link) " *
                                  "with a TSS size-factor offset; Wald test of the group " *
                                  "coefficient; Benjamini-Hochberg adjustment over the fitted taxa"
            @test all(r -> r["status"] == "ok", res["rows"])
            @test isapprox(byt["t_up"]["estimate"], log(4); atol=0.5)
            @test isapprox(byt["t_up"]["log2_fold_change"], 2; atol=0.8)
            @test byt["t_up"]["pvalue"] < 0.01
            @test byt["t_down"]["estimate"] < 0
            @test abs(byt["t_flat"]["estimate"]) < 0.6
            @test [byt[t]["padj"] for t in effect_taxa] ≈
                  bh_adjust([byt[t]["pvalue"] for t in effect_taxa])
            # Swapping the reference flips the sign.
            swapped = differential_abundance(effect, effect_samples, effect_taxa, effect_groups;
                                             reference="B", contrast="A")
            sb = Dict(r["taxon"] => r for r in swapped["rows"])
            @test sb["t_up"]["estimate"] ≈ -byt["t_up"]["estimate"] rtol=1e-6

            @testset "matches a direct MASS::glm.nb call" begin
                off = log.(tss_factors(effect, effect_samples))
                for (j, t) in enumerate(effect_taxa)
                    y = effect[:, j]
                    g = effect_groups
                    direct = rcopy(R"""
                        local({
                          fit <- MASS::glm.nb($y ~ factor($g, levels = c("A", "B")) + offset($off),
                                              control = glm.control(maxit = 100))
                          co <- summary(fit)$coefficients[2, ]
                          c(co[[1]], co[[2]], co[[4]], fit$theta)
                        })
                    """)
                    r = byt[t]
                    @test r["estimate"] ≈ direct[1] rtol=1e-6
                    @test r["standard_error"] ≈ direct[2] rtol=1e-6
                    @test r["pvalue"] ≈ direct[3] rtol=1e-6
                    @test r["dispersion_theta"] ≈ direct[4] rtol=1e-6
                end
                @test res["config"]["dispersion"] == "glm_nb"
            end
        end
    end

    @testset "glmGamPoi path matches a direct glmGamPoi::test_de call" begin
        if !HAVE_GLMGAMPOI
            # Issue #37's contract: these comparisons fail, not skip, in CI.
            @test !_GLMGAMPOI_IN_CI
            @test_skip false
        else
            res = differential_abundance(effect, effect_samples, effect_taxa, effect_groups;
                                         reference="A", contrast="B",
                                         config=DifferentialConfig(dispersion="glmGamPoi"))
            @test res["status"] == "ok"
            @test res["method"] == "Negative-binomial GLM per taxon (glmGamPoi::glm_gp, log link) " *
                                  "with a TSS size-factor offset; quasi-likelihood F-test of the " *
                                  "group contrast (glmGamPoi::test_de) with overdispersion shrinkage; " *
                                  "Benjamini-Hochberg adjustment over the fitted taxa"
            @test res["config"]["dispersion"] == "glmGamPoi"
            byt = Dict(r["taxon"] => r for r in res["rows"])
            off = log.(tss_factors(effect, effect_samples))
            g = effect_groups
            # The reference is a direct glmGamPoi::test_de call here in R, not
            # the fitted path under test: the same model and the same published
            # quasi-likelihood F-test, computed independently. lfc is log2 and
            # lfc_se its standard error, so both are scaled by log(2) to meet
            # the natural-log convention of every method's estimate and se.
            # theta inverts glm_gp's negative-binomial overdispersion, not the
            # quasi-likelihood scale the F-test divides by. One matrix column
            # per quantity, one row per taxon.
            direct = rcopy(R"""
                local({
                  g <- factor($g, levels = c("A", "B"))
                  gp <- glmGamPoi::glm_gp(t($effect), design = model.matrix(~ g),
                          size_factors = exp($off), overdispersion_shrinkage = TRUE)
                  td <- glmGamPoi::test_de(gp, contrast = "gB", max_lfc = Inf,
                                           compute_lfc_se = TRUE)
                  cbind(td$pval, td$f_statistic, td$lfc * log(2), td$lfc_se * log(2),
                        1 / gp$overdispersions)
                })
            """)
            for (j, t) in enumerate(effect_taxa)
                r = byt[t]
                @test r["status"] == "ok"
                @test r["pvalue"] ≈ direct[j, 1] rtol=1e-6
                @test r["statistic"] ≈ direct[j, 2] rtol=1e-6
                @test r["estimate"] ≈ direct[j, 3] rtol=1e-6
                @test r["standard_error"] ≈ direct[j, 4] rtol=1e-6
                @test r["log2_fold_change"] ≈ direct[j, 3] / log(2) rtol=1e-6
                @test r["dispersion_theta"] ≈ direct[j, 5] rtol=1e-6
            end
        end
    end

    @testset "glmGamPoi unusable overdispersions are isolated per taxon" begin
        if !HAVE_GLMGAMPOI
            # Issue #37's contract: these comparisons fail, not skip, in CI.
            @test !_GLMGAMPOI_IN_CI
            @test_skip false
        else
            # test_de refits the reduced model from the shrinkage list's
            # dispersion trend and divides by ql_disp_shrunken, so altering
            # `overdispersions` after the fit changes theta, the boundary check
            # and lfc_se (predict() weights by it), never the F statistic or
            # its p-value.
            MetaManifold.RRuntime.with_r_lock() do
                reval(raw"""
                    test_original_gp <- get("glm_gp", asNamespace("glmGamPoi"))
                    test_od <- 0
                    assignInNamespace("glm_gp", function(...) {
                        fit <- test_original_gp(...)
                        fit$overdispersions[1] <- test_od
                        fit
                    }, ns="glmGamPoi")
                """)
                try
                    off = log.(tss_factors(effect, effect_samples))
                    # A zero overdispersion is the Poisson boundary: marked, with
                    # the statistics kept and no finite theta, as under glm_nb.
                    # A negative or non-finite one fails its taxon alone.
                    for (od, status, tested) in ((0.0, "boundary", true), (-1.0, "failed", false),
                                                 (NaN, "failed", false))
                        RCall.globalEnv[:test_od] = od
                        rows = fit_nb(effect, effect_groups, off; levels=("A", "B"),
                                      dispersion="glmGamPoi")
                        @test rows.status[1] == status
                        @test isnothing(rows.pvalue[1]) == !tested
                        @test isnothing(rows.theta[1])
                        @test occursin("overdispersion", rows.note[1])
                        @test all(rows.status[2:end] .== "ok")
                    end
                finally
                    reval(raw"""
                        assignInNamespace("glm_gp", test_original_gp, ns="glmGamPoi")
                        rm(test_original_gp, test_od)
                    """)
                end
            end
        end
    end

    @testset "Condition labels never change the fits or reach R as code" begin
        if !HAVE_GLMGAMPOI
            # Issue #37's contract: these comparisons fail, not skip, in CI.
            @test !_GLMGAMPOI_IN_CI
            @test_skip false
        else
            # Condition labels join group, run and sub-group names with '/', and
            # those names may carry '-' and '.'. test_de parses and evaluates a
            # text contrast as R code, so the contrast goes to it as numeric
            # weights. These labels, and one that reads as R code, must give the
            # A/B results under both dispersions, and that code must never run.
            # The coded label opens with '[' so that the text the old path built,
            # "da_g[...]", indexed the live factor da_g and so ran the code.
            off = log.(tss_factors(effect, effect_samples))
            evaluated = "mm_contrast_label_evaluated"
            labels = (("run-A", "run-B"), ("grpA/run_1", "grpB/run_2"), ("2024-01", "2024-02"),
                      ("A", "[assign(\"$evaluated\", TRUE, envir = globalenv())]"))
            for dispersion in ("glm_nb", "glmGamPoi")
                base = fit_nb(effect, effect_groups, off; levels=("A", "B"), dispersion)
                @test all(base.status .== "ok")
                for (ref, con) in labels
                    groups = [g == "A" ? ref : con for g in effect_groups]
                    rows = fit_nb(effect, groups, off; levels=(ref, con), dispersion)
                    @test rows.status == base.status
                    for col in (:estimate, :se, :statistic, :pvalue, :theta)
                        @test all(isapprox.(rows[!, col], base[!, col]; rtol=1e-10))
                    end
                end
            end
            @test !rcopy(R"exists($evaluated, envir = globalenv())")
        end
    end

    @testset "Degenerate and filtered taxa are reported, not dropped" begin
        if !HAVE_MASS
            @test_skip false
        else
            counts = hcat(effect, fill(5, 24), vcat(fill(0, 20), [3, 0, 1, 0]))
            taxa = vcat(effect_taxa, ["t_const", "t_rare"])
            res = differential_abundance(counts, effect_samples, taxa, effect_groups;
                                         reference="A", contrast="B",
                                         config=DifferentialConfig("tss", 0.2))
            byt = Dict(r["taxon"] => r for r in res["rows"])
            @test length(res["rows"]) == 5
            @test res["status"] == "partial"
            c = byt["t_const"]
            @test c["status"] == "failed"
            @test occursin("constant", c["note"])
            @test all(isnothing, (c["estimate"], c["standard_error"], c["pvalue"], c["padj"]))
            r = byt["t_rare"]
            @test r["status"] == "filtered"
            @test occursin("min_prevalence", r["note"])
            @test isnothing(r["padj"])
            @test r["prevalence"] ≈ 2 / 24
            d = res["diagnostics"]
            @test (d["n_taxa"], d["n_tested"], d["n_failed"], d["n_filtered"]) == (5, 3, 1, 1)
            # The BH family is the three fitted taxa only.
            @test [byt[t]["padj"] for t in effect_taxa] ≈
                  bh_adjust([byt[t]["pvalue"] for t in effect_taxa])
            # Unfitted rows sort last.
            @test [x["taxon"] for x in res["rows"][4:5]] ⊆ ["t_const", "t_rare"]
        end
    end

    @testset "A sample with no reads is left out and named, not a refusal" begin
        if !HAVE_MASS
            @test_skip false
        else
            # One empty sample per group, as a blank emptied by primer trimming would be.
            counts = vcat(effect, zeros(Int, 2, 3))
            samples = vcat(effect_samples, ["blank_A", "blank_B"])
            groups = vcat(effect_groups, ["A", "B"])
            res = differential_abundance(counts, samples, effect_taxa, groups;
                                         reference="A", contrast="B")
            ref = differential_abundance(effect, effect_samples, effect_taxa, effect_groups;
                                         reference="A", contrast="B")
            @test res["diagnostics"]["samples_without_reads"] == ["blank_A", "blank_B"]
            @test ref["diagnostics"]["samples_without_reads"] == String[]
            @test res["n_samples"] == ref["n_samples"]
            @test [r["pvalue"] for r in res["rows"]] ≈ [r["pvalue"] for r in ref["rows"]]
            @test !any(s -> s["sample"] in ("blank_A", "blank_B"), res["size_factors"])
            # A group left with no samples is still refused, and the message says why.
            e = try
                differential_abundance(vcat(effect[13:24, :], zeros(Int, 1, 3)),
                                       vcat(effect_samples[13:24], ["blank_A"]), effect_taxa,
                                       vcat(effect_groups[13:24], ["A"]); reference="A", contrast="B")
                nothing
            catch err
                err
            end
            @test e isa ArgumentError
            @test occursin("blank_A", sprint(showerror, e))
        end
    end

    @testset "A taxon absent from one group is refused, not reported as p≈1" begin
        if !HAVE_MASS
            @test_skip false
        else
            # 'only_b' has no reads in any A sample: complete separation.
            only_b = vcat(fill(0, 12), [50, 80, 120, 30, 60, 90, 40, 70, 110, 55, 65, 85])
            counts = hcat(effect, only_b)
            taxa = vcat(effect_taxa, ["only_b"])
            res = differential_abundance(counts, effect_samples, taxa, effect_groups;
                                         reference="A", contrast="B")
            byt = Dict(r["taxon"] => r for r in res["rows"])
            s = byt["only_b"]
            @test s["status"] == "failed"
            @test occursin("'A'", s["note"]) && occursin("complete separation", s["note"])
            # The default path's test is the Wald test, and the note says so.
            @test occursin("the Wald test is undefined", s["note"])
            @test all(isnothing, (s["estimate"], s["standard_error"], s["pvalue"], s["padj"]))
            # The BH family is the three other taxa only.
            @test res["diagnostics"]["n_tested"] == 3
            @test [byt[t]["padj"] for t in effect_taxa] ≈
                  bh_adjust([byt[t]["pvalue"] for t in effect_taxa])

            # Control: the direct fit converges and reports p near 1, which is
            # the value the check above keeps out of the results.
            off = log.(tss_factors(counts, effect_samples))
            g = effect_groups
            direct = rcopy(R"""
                local({
                  fit <- MASS::glm.nb($only_b ~ factor($g, levels = c("A", "B")) + offset($off),
                                      control = glm.control(maxit = 100))
                  c(as.numeric(fit$converged), summary(fit)$coefficients[2, 4])
                })
            """)
            @test direct[1] == 1 && direct[2] > 0.9
        end
    end

    @testset "Zero-read taxa stay out of the shared glmGamPoi fit" begin
        if !HAVE_MASS
            @test_skip false
        else
            zeros2 = zeros(Int, size(effect, 1), 2)
            counts = hcat(effect, zeros2)
            taxa = vcat(effect_taxa, ["z1", "z2"])
            # glm_nb fits each taxon alone and keeps refusing a constant one.
            res = differential_abundance(counts, effect_samples, taxa, effect_groups;
                                         reference="A", contrast="B")
            byt = Dict(r["taxon"] => r for r in res["rows"])
            @test byt["z1"]["status"] == "failed"
            @test occursin("constant", byt["z1"]["note"])
        end
        if !HAVE_GLMGAMPOI
            @test !_GLMGAMPOI_IN_CI
            @test_skip false
        else
            cfg = DifferentialConfig(dispersion="glmGamPoi")
            base = differential_abundance(effect, effect_samples, effect_taxa, effect_groups;
                                          reference="A", contrast="B", config=cfg)
            with = differential_abundance(hcat(effect, zeros(Int, size(effect, 1), 2)),
                                          effect_samples, vcat(effect_taxa, ["z1", "z2"]),
                                          effect_groups; reference="A", contrast="B", config=cfg)
            b0 = Dict(r["taxon"] => r for r in base["rows"])
            b1 = Dict(r["taxon"] => r for r in with["rows"])
            for t in effect_taxa, k in ("estimate", "standard_error", "statistic", "pvalue", "padj")
                @test b1[t][k] ≈ b0[t][k]
            end
            @test b1["z1"]["status"] == "filtered"
            @test occursin("no reads in any sample", b1["z1"]["note"])
            @test isnothing(b1["z1"]["pvalue"])
        end
    end

    @testset "glmGamPoi separation note does not name the Wald test" begin
        if !HAVE_GLMGAMPOI
            @test !_GLMGAMPOI_IN_CI
            @test_skip false
        else
            only_b = vcat(fill(0, 12), [50, 80, 120, 30, 60, 90, 40, 70, 110, 55, 65, 85])
            res = differential_abundance(hcat(effect, only_b), effect_samples,
                                         vcat(effect_taxa, ["only_b"]), effect_groups;
                                         reference="A", contrast="B",
                                         config=DifferentialConfig(dispersion="glmGamPoi"))
            note = Dict(r["taxon"] => r for r in res["rows"])["only_b"]["note"]
            @test occursin("complete separation", note)
            @test !occursin("Wald", note)
        end
    end

    @testset "No fittable taxon is an explicit error" begin
        if !HAVE_MASS
            @test_skip false
        else
            e = try
                differential_abundance(fill(5, 4, 2), ["a", "b", "c", "d"], ["x", "y"],
                                       ["A", "A", "B", "B"]; reference="A", contrast="B")
                nothing
            catch err
                err
            end
            @test e isa ErrorException
            @test occursin("no taxon could be fitted", e.msg)
        end
    end

    @testset "Volcano chart" begin
        res = Dict{String,Any}(
            "groups" => Dict("reference" => "A", "contrast" => "B"),
            "rows" => [
                Dict{String,Any}("taxon" => "x", "log2_fold_change" => 2.0, "pvalue" => 1e-4, "padj" => 1e-3),
                Dict{String,Any}("taxon" => "y", "log2_fold_change" => -0.1, "pvalue" => 0.6, "padj" => 0.6),
                Dict{String,Any}("taxon" => "z", "log2_fold_change" => nothing, "pvalue" => nothing, "padj" => nothing),
            ])
        fig = volcano_chart(res)
        @test length(fig["data"]) == 2
        xs = reduce(vcat, [collect(t["x"]) for t in fig["data"]])
        @test sort(xs) == [-0.1, 2.0]
        @test occursin("B vs A", fig["layout"]["title"]["text"])
    end

    @testset "Config value checks" begin
        SV = MetaManifold.Server
        @test isnothing(SV._config_value_error("analysis.differential.offset", "rle"))
        @test !isnothing(SV._config_value_error("analysis.differential.offset", "css"))
        @test isnothing(SV._config_value_error("analysis.differential.min_prevalence", 0.1))
        @test isnothing(SV._config_value_error("analysis.differential.method", "clr_welch"))
        @test !isnothing(SV._config_value_error("analysis.differential.method", "ancombc"))
        # Like every other enum key, the config route takes exact spellings.
        for dispersion in ("glm_nb", "glmGamPoi")
            @test isnothing(SV._config_value_error("analysis.differential.dispersion", dispersion))
        end
        # "ml" was the pre-release spelling of glm_nb and is not accepted;
        # case and spaces are DifferentialConfig's lenience, not the route's.
        for dispersion in ("shrinkage", "ml", "", nothing, 1, true, ["glm_nb"],
                           " GLM_NB ", "  GLMGAMPOI ", "GLMGAMPOI")
            @test !isnothing(SV._config_value_error("analysis.differential.dispersion", dispersion))
        end
    end

    @testset "CLR transform" begin
        @test clr_transform([1.0 exp(1) exp(2)]) ≈ [-1.0 0.0 1.0]
        z = clr_transform([1.0 2 3 4; 5 1 1 9; 0.5 0.25 8 2])
        @test all(abs.(sum(z; dims=2)) .< 1e-12)
        # Scale invariance: a sample's CLR does not depend on its library size.
        @test clr_transform([10.0 20 30 40]) ≈ clr_transform([1.0 2 3 4])
        @test_throws ArgumentError clr_transform([0.0 1 2])
        @test_throws ArgumentError clr_transform([NaN 1 2])
    end

    clr_config = DifferentialConfig(; method="clr_welch")

    @testset "CLR + Welch: estimate is the difference of group mean CLRs" begin
        if !HAVE_ZCOMP
            @test_skip false
        else
            res = differential_abundance(effect, effect_samples, effect_taxa, effect_groups;
                                         reference="A", contrast="B", config=clr_config)
            @test res["effect"] == Dict("key" => "estimate", "label" => "CLR difference")
            @test isempty(res["size_factors"])
            @test res["config"]["method"] == "clr_welch" && !haskey(res["config"], "offset")
            @test res["diagnostics"]["zero_replacement"]["zeros_replaced"] == 0
            @test occursin("Welch", res["method"]) && occursin("cmultRepl", res["method"])
            # Known answer, independent of R: the estimate is mean(B) - mean(A)
            # of each taxon's CLR.
            z = clr_transform(Float64.(effect))
            a = effect_groups .== "A"; b = .!a
            expected = vec(sum(z[b, :]; dims=1)) ./ count(b) .- vec(sum(z[a, :]; dims=1)) ./ count(a)
            byt = Dict(r["taxon"] => r for r in res["rows"])
            for (j, t) in enumerate(effect_taxa)
                @test byt[t]["status"] == "ok"
                @test byt[t]["estimate"] ≈ expected[j] rtol=1e-8
                @test isnothing(byt[t]["log2_fold_change"]) && isnothing(byt[t]["dispersion_theta"])
                @test 0 <= byt[t]["pvalue"] <= 1 && !isnothing(byt[t]["padj"])
            end
            @test byt["t_up"]["estimate"] > 0 && byt["t_down"]["estimate"] < 0
            @test byt["t_up"]["padj"] < 0.05 && byt["t_down"]["padj"] < 0.05

            @testset "matches a direct Welch t.test, with unequal groups" begin
                # 12 A against 3 B: the case where pooled and Welch variances differ.
                keep = 1:15
                g = effect_groups[keep]
                un = differential_abundance(effect[keep, :], effect_samples[keep], effect_taxa, g;
                                            reference="A", contrast="B", config=clr_config)
                ub = Dict(r["taxon"] => r for r in un["rows"])
                zk = clr_transform(Float64.(effect[keep, :]))
                for (j, t) in enumerate(effect_taxa)
                    y = zk[:, j]
                    direct = rcopy(R"""
                        local({
                          tt <- stats::t.test($y[$g == "B"], $y[$g == "A"], var.equal = FALSE)
                          c(tt$estimate[[1]] - tt$estimate[[2]], tt$stderr, tt$statistic[[1]], tt$p.value)
                        })
                    """)
                    @test ub[t]["estimate"] ≈ direct[1] rtol=1e-10
                    @test ub[t]["standard_error"] ≈ direct[2] rtol=1e-10
                    @test ub[t]["statistic"] ≈ direct[3] rtol=1e-10
                    @test ub[t]["pvalue"] ≈ direct[4] rtol=1e-8
                end
                # Control: the pooled-variance test gives a different p-value
                # here, so the parity above can tell the two apart.
                y = zk[:, 1]
                pooled = rcopy(R"stats::t.test($y[$g == 'B'], $y[$g == 'A'], var.equal = TRUE)$p.value")
                @test !isapprox(ub["t_up"]["pvalue"], pooled; rtol=1e-3)
            end
        end
        # Refused before R is reached: Welch needs a variance in each group.
        @test_throws ArgumentError differential_abundance(effect[[1, 2, 13], :], effect_samples[[1, 2, 13]],
            effect_taxa, ["A", "A", "B"]; reference="A", contrast="B", config=clr_config)
    end

    @testset "Zero replacement matches a direct zCompositions::cmultRepl call" begin
        if !HAVE_ZCOMP
            @test_skip false
        else
            x = [0 3 0 12 5; 7 0 1 0 9; 2 2 2 2 2; 0 6 4 30 1; 5 1 0 3 0]
            out = replace_zeros(x; frac=0.65)
            direct = rcopy(R"""
                as.matrix(zCompositions::cmultRepl($(Float64.(x)), label = 0, method = "GBM",
                          output = "prop", frac = 0.65, z.warning = 1, z.delete = FALSE,
                          suppress.print = TRUE))
            """)
            @test out.proportions ≈ direct rtol=1e-12
            @test out.zeros_replaced == count(==(0), x)
            @test all(>(0), out.proportions)
            @test vec(sum(out.proportions; dims=2)) ≈ ones(5)
            # The ratios among a sample's observed taxa are kept.
            @test out.proportions[1, 2] / out.proportions[1, 4] ≈ 3 / 12
            # A sample without zeros is its closure; it has no imputed mass.
            @test out.proportions[3, :] ≈ fill(0.2, 5)
            @test out.imputed_mass[3] == 0.0
            @test out.imputed_mass[1] ≈ out.proportions[1, 1] + out.proportions[1, 3]
            # No zero at all: cmultRepl is not called, the closure is returned.
            @test replace_zeros([1 3; 2 2]).proportions ≈ [0.25 0.75; 0.5 0.5]

            msg = try replace_zeros([0 3 4; 1 0 5; 0 2 6]; taxa=["lone", "q", "r"]); "" catch e; e.msg end
            @test occursin("'lone'", msg) && occursin("min_prevalence", msg)
            msg = try replace_zeros([0 0; 3 4; 1 2]; samples=["empty", "b", "c"]); "" catch e; e.msg end
            @test occursin("'empty'", msg)
            @test_throws ArgumentError replace_zeros(reshape([1, 2, 3], 3, 1))
        end
    end

    @testset "CLR: cmultRepl output is checked sample by sample" begin
        # Pure Julia: no R is needed to check what cmultRepl hands back.
        check = MetaManifold.Differential._check_compositions
        mask = Bool[1 0 0; 0 0 0]
        good = [0.1 0.3 0.6; 0.2 0.3 0.5]
        @test check(good, mask, ["a", "b"]) === good
        for (bad, why) in (([0.0 0.4 0.6; 0.2 0.3 0.5], "a replaced zero left at 0"),
                           ([NaN 0.4 0.6; 0.2 0.3 0.5], "a non-finite value"),
                           ([0.1 0.4 0.6; 0.2 0.3 0.5], "a row that does not sum to 1"))
            msg = try check(bad, mask, ["first", "second"]); "" catch e; e.msg end
            @test occursin("'first'", msg) && occursin("min_prevalence", msg)
        end
        # The failing sample is the one named, not always the first.
        msg = try check([0.1 0.3 0.6; 0.2 0.3 0.6], mask, ["a", "b"]); "" catch e; e.msg end
        @test occursin("'b'", msg) && occursin("0 replaced zeros", msg)
        @test_throws ErrorException check(good[:, 1:2], mask, ["a", "b"])
    end

    @testset "CLR: min_prevalence is applied before zero replacement" begin
        if !HAVE_ZCOMP
            @test_skip false
        else
            # Six samples x five taxa: 'ghost' has no reads anywhere, 'rare' one
            # read in one sample, 'r' is in four of six, 'p' and 'q' in all.
            x = [10 20 2 0 0; 12 18 0 0 0; 11 19 3 3 0; 30 8 0 0 0; 28 9 4 0 0; 33 7 5 0 0]
            s = ["s$i" for i in 1:6]
            taxa = ["p", "q", "r", "rare", "ghost"]
            g = ["A", "A", "A", "B", "B", "B"]
            res = differential_abundance(x, s, taxa, g; reference="A", contrast="B",
                                         config=DifferentialConfig("tss", 0.5; method="clr_welch"))
            byt = Dict(r["taxon"] => r for r in res["rows"])
            @test byt["ghost"]["status"] == "filtered"
            @test occursin("not part of the composition", byt["ghost"]["note"])
            @test byt["rare"]["status"] == "filtered"
            @test occursin("min_prevalence", byt["rare"]["note"])
            @test all(t -> byt[t]["status"] == "ok", ("p", "q", "r"))
            zr = res["diagnostics"]["zero_replacement"]
            @test zr["n_taxa_in_composition"] == 3 && zr["n_taxa_unobserved"] == 1
            # Only r's two zeros are replaced; rare's five zeros are not.
            @test zr["zeros_replaced"] == 2
            @test 0 < zr["max_imputed_fraction"] < 1
            @test zr["median_imputed_fraction"] == 0.0

            # The fit saw the 3-taxon composition: 'rare' contributed nothing.
            z = clr_transform(replace_zeros(x[:, 1:3]).proportions)
            a = g .== "A"
            @test byt["p"]["estimate"] ≈ sum(z[.!a, 1]) / 3 - sum(z[a, 1]) / 3 rtol=1e-8

            # Without the threshold, 'rare' (one sample) reaches cmultRepl,
            # whose prior is undefined for it; the refusal names the fix.
            msg = try
                differential_abundance(x, s, taxa, g; reference="A", contrast="B", config=clr_config)
                ""
            catch e
                e.msg
            end
            @test occursin("'rare'", msg) && occursin("min_prevalence", msg)

            @test_throws ArgumentError differential_abundance(x[:, [1, 5]], s, ["p", "ghost"], g;
                reference="A", contrast="B", config=clr_config)
        end
    end

    @testset "CLR: a sparse table with rare taxa runs once min_prevalence is set" begin
        if !HAVE_ZCOMP
            @test_skip false
        else
            # 24 samples (12 A, 12 B) x 211 taxa, about 90% zeros, built from a
            # fixed formula: 6 common taxa in every sample ('c1' is four times
            # as abundant in B), 4 moderate taxa in two thirds of the samples,
            # one sparse taxon in 3 of 24 samples (87.5% zeros, which cmultRepl's
            # default z.delete would drop), and 200 rare taxa in 1 or 2 samples.
            n = 24
            grp = vcat(fill("A", 12), fill("B", 12))
            common = [100 + (37i + 11j) % 200 for i in 1:n, j in 1:6]
            common[13:24, 1] .*= 4
            moderate = [(i + j) % 3 == 0 ? 0 : 5 + (i * j) % 7 for i in 1:n, j in 1:4]
            sparse = [i in (1, 9, 17) ? 4 : 0 for i in 1:n]
            rare = zeros(Int, n, 200)
            for k in 1:200
                rare[(7k) % n + 1, k] = 1 + k % 3
                iseven(k) && (rare[(13k) % n + 1, k] = 1 + k % 2)
            end
            counts = hcat(common, moderate, sparse, rare)
            taxa = vcat(["c$j" for j in 1:6], ["m$j" for j in 1:4], ["sparse"], ["rare$k" for k in 1:200])
            samples = ["s$i" for i in 1:n]
            @test count(==(0), counts) / length(counts) > 0.85
            @test all(k -> 1 <= count(>(0), rare[:, k]) <= 2, 1:200)

            # Unfiltered, the rare taxa reach the replacement and are refused.
            msg = try
                differential_abundance(counts, samples, taxa, grp; reference="A", contrast="B",
                                       config=clr_config)
                ""
            catch e
                e.msg
            end
            @test occursin("min_prevalence", msg)

            # min_prevalence = 0.1 keeps taxa seen in 3 or more of 24 samples.
            res = differential_abundance(counts, samples, taxa, grp; reference="A", contrast="B",
                                         config=DifferentialConfig("tss", 0.1; method="clr_welch"))
            byt = Dict(r["taxon"] => r for r in res["rows"])
            d = res["diagnostics"]
            @test d["n_tested"] == 11 && d["n_filtered"] == 200 && d["n_failed"] == 0
            @test res["status"] == "ok"
            @test all(k -> byt["rare$k"]["status"] == "filtered", 1:200)
            # The sparse taxon is tested, not silently dropped by cmultRepl.
            @test byt["sparse"]["status"] == "ok" && !isnothing(byt["sparse"]["pvalue"])
            @test byt["c1"]["estimate"] > 0 && byt["c1"]["padj"] < 0.05
            zr = d["zero_replacement"]
            @test zr["n_taxa_in_composition"] == 11
            @test zr["zeros_replaced"] == count(==(0), counts[:, 1:11])
            @test isempty(zr["warnings"])

            # What filtering bought: replacing over every taxon seen in 2 or
            # more samples instead puts far more imputed mass in each sample.
            wide = findall(j -> count(>(0), counts[:, j]) >= 2, axes(counts, 2))
            unfiltered = replace_zeros(counts[:, wide])
            med(v) = (s = sort(v); (s[n ÷ 2] + s[n ÷ 2 + 1]) / 2)
            @test med(unfiltered.imputed_mass) > 5 * zr["median_imputed_fraction"]
            @test maximum(unfiltered.imputed_mass) > zr["max_imputed_fraction"]
        end
    end

    @testset "CLR: constant log-ratios are refused with their reason" begin
        if !HAVE_ZCOMP
            @test_skip false
        else
            # p and q in the same 1:1 ratio everywhere: both CLRs are constant
            # (zero), so neither can be fitted and the whole test is refused.
            e = try
                differential_abundance([5 5; 7 7; 9 9; 4 4], ["a", "b", "c", "d"], ["p", "q"],
                                       ["A", "A", "B", "B"]; reference="A", contrast="B", config=clr_config)
                nothing
            catch err
                err
            end
            @test e isa ErrorException
            @test occursin("no taxon could be fitted", e.msg)
            @test occursin("constant", e.msg)
        end
    end

    @testset "Route: two runs through the in-process router" begin
        _da_fixture() do
            r = _da_post("studyD", Dict("runs" => [Dict("run" => "runA"), Dict("run" => "runB")],
                                        "table" => "merged", "rank" => "Genus"))
            body = JSON3.read(String(r.body))
            if !HAVE_MASS
                @test r.status == 503
                @test body.error == "r_unavailable"
            else
                @test r.status == 200
                @test body.rank == "Genus"
                @test body.groups.reference == "runA" && body.groups.contrast == "runB"
                @test body.n_samples.runA == 4 && body.n_samples.runB == 4
                @test length(body.size_factors) == 8
                byt = Dict(String(x.taxon) => x for x in body.rows)
                @test Set(keys(byt)) == Set(["Up", "Flat", "Down"])
                @test byt["Up"].estimate > 0 && byt["Down"].estimate < 0
                @test all(x -> x.padj !== nothing, body.rows)
                @test haskey(body, :figure) && length(body.figure.data) >= 1
                # Aggregation pooled the two Up rows: the route's estimate is the
                # library's on the summed counts.
                up_a = [5, 8, 6, 7]; up_b = [40, 55, 35, 60]
                mat = hcat(vcat(up_a, up_b), vcat([30, 25, 35, 28], [27, 33, 29, 31]),
                           vcat([50, 60, 45, 55], [6, 4, 9, 5]))
                direct = differential_abundance(mat, ["a$i" for i in 1:8], ["Up", "Flat", "Down"],
                                                vcat(fill("runA", 4), fill("runB", 4));
                                                reference="runA", contrast="runB")
                up = only(filter(x -> x["taxon"] == "Up", direct["rows"]))
                @test byt["Up"].estimate ≈ up["estimate"] rtol=1e-8
            end

            r = _da_post("studyD", Dict("runs" => [Dict("run" => "runA")], "table" => "merged"))
            @test r.status == 400
            @test JSON3.read(String(r.body)).error == "two_conditions_required"

            r = _da_post("noSuchStudy", Dict("runs" => [Dict("run" => "runA"), Dict("run" => "runB")]))
            @test r.status == 404
        end
    end

    @testset "Route: clr_welch selected by the study config" begin
        _da_fixture() do
            root = MetaManifold.Server.ServerState._root[]
            write(joinpath(root, "data", "studyD", "pipeline.yml"),
                  "analysis:\n  differential:\n    method: clr_welch\n    replacement_delta: 0.5\n")
            r = _da_post("studyD", Dict("runs" => [Dict("run" => "runA"), Dict("run" => "runB")],
                                        "table" => "merged", "rank" => "Genus"))
            body = JSON3.read(String(r.body))
            if !HAVE_ZCOMP
                HAVE_R ? (@test r.status == 503 && body.error == "r_unavailable") :
                         (@test_skip r.status == 200)
            else
                @test r.status == 200
                @test body.effect.key == "estimate" && body.effect.label == "CLR difference"
                @test body.config.method == "clr_welch" && body.config.replacement_delta == 0.5
                @test isempty(body.size_factors)
                @test body.diagnostics.zero_replacement.zeros_replaced == 0
                @test body.diagnostics.zero_replacement.median_imputed_fraction == 0
                byt = Dict(String(x.taxon) => x for x in body.rows)
                @test byt["Up"].estimate > 0 && byt["Down"].estimate < 0
                @test all(x -> x.log2_fold_change === nothing, body.rows)
                @test occursin("CLR difference", body.figure.layout.xaxis.title)
            end

            write(joinpath(root, "data", "studyD", "pipeline.yml"),
                  "analysis:\n  differential:\n    method: clr_welch\n    replacement_delta: 1.5\n")
            r = _da_post("studyD", Dict("runs" => [Dict("run" => "runA"), Dict("run" => "runB")],
                                        "table" => "merged", "rank" => "Genus"))
            @test r.status == 400
            @test JSON3.read(String(r.body)).error == "invalid_config"
        end
    end

    ## Without zCompositions, clr_welch refuses with ZCompositionsUnavailable and
    # the route answers 503. CI installs the package into R's base library, where
    # it cannot be hidden from .libPaths(), so the testset instead binds a
    # `requireNamespace` in R's global environment that reports zCompositions
    # missing and defers to base for every other package. reval evaluates there,
    # so the production probe sees the package as absent on any machine.
    @testset "clr_welch without zCompositions is a 503" begin
        if !HAVE_R
            @test_skip false    # the clr_welch route test above covers this case
        else
            reval("""requireNamespace <- function(package, ...) {
                if (identical(package, "zCompositions")) FALSE
                else base::requireNamespace(package, ...)
            }""")
            try
                @test !rcopy(Bool, reval("requireNamespace('zCompositions', quietly = TRUE)"))
                e = try
                    differential_abundance([5 6; 7 3; 9 4; 4 8], ["a", "b", "c", "d"], ["p", "q"],
                                           ["A", "A", "B", "B"]; reference="A", contrast="B",
                                           config=DifferentialConfig(; method="clr_welch"))
                    nothing
                catch err
                    err
                end
                @test e isa ZCompositionsUnavailable
                @test occursin("renv::restore()", sprint(showerror, e))

                _da_fixture() do
                    root = MetaManifold.Server.ServerState._root[]
                    write(joinpath(root, "data", "studyD", "pipeline.yml"),
                          "analysis:\n  differential:\n    method: clr_welch\n")
                    r = _da_post("studyD", Dict("runs" => [Dict("run" => "runA"), Dict("run" => "runB")],
                                                "table" => "merged", "rank" => "Genus"))
                    body = JSON3.read(String(r.body))
                    @test r.status == 503
                    @test body.error == "r_unavailable"
                    @test occursin("zCompositions", body.message)
                end
            finally
                reval("rm(requireNamespace)")
            end
            @test !rcopy(Bool, reval("exists('requireNamespace', envir = globalenv(), inherits = FALSE)"))
            @test rcopy(Bool, reval("requireNamespace('zCompositions', quietly = TRUE)")) == HAVE_ZCOMP
        end
    end

    ## Without glmGamPoi, dispersion: glmGamPoi refuses with
    # GlmGamPoiUnavailable and the route answers 503. As above, a
    # `requireNamespace` bound in R's global environment reports glmGamPoi
    # missing and defers to base for every other package, so the production
    # probe sees the package as absent on any machine. MASS is probed first
    # and must be real, so this testset needs it.
    @testset "nb_glm without glmGamPoi refuses with GlmGamPoiUnavailable and a 503" begin
        if !HAVE_MASS
            @test_skip false    # without MASS the glm_nb path's own guard fires first
        else
            reval("""requireNamespace <- function(package, ...) {
                if (identical(package, "glmGamPoi")) FALSE
                else base::requireNamespace(package, ...)
            }""")
            try
                @test !rcopy(Bool, reval("requireNamespace('glmGamPoi', quietly = TRUE)"))
                e = try
                    fit_nb([5 6; 7 3; 9 4; 4 8], ["A", "A", "B", "B"], [0.0, 0.0, 0.0, 0.0];
                           levels=("A", "B"), dispersion="glmGamPoi")
                    nothing
                catch err
                    err
                end
                @test e isa GlmGamPoiUnavailable
                @test occursin("renv::restore()", sprint(showerror, e))
                @test occursin("dispersion: glm_nb", sprint(showerror, e))
                _da_fixture() do
                    root = MetaManifold.Server.ServerState._root[]
                    write(joinpath(root, "data", "studyD", "pipeline.yml"),
                          "analysis:\n  differential:\n    dispersion: glmGamPoi\n")
                    response = _da_post("studyD", Dict("runs" => [Dict("run" => "runA"), Dict("run" => "runB")],
                                                       "table" => "merged", "rank" => "Genus"))
                    body = JSON3.read(String(response.body))
                    @test response.status == 503
                    @test body.error == "r_unavailable"
                    @test occursin("glmGamPoi", body.message)
                end
                # The override defers to base for everything else, so the
                # default dispersion still fits normally with it in place:
                # the injected-effect dataset, measured with MASS::glm.nb,
                # reaches status ok on its own.
                r = fit_nb(effect, effect_groups, log.(tss_factors(effect, effect_samples));
                           levels=("A", "B"))
                @test all(r.status .== "ok")
            finally
                reval("rm(requireNamespace)")
            end
            @test !rcopy(Bool, reval("exists('requireNamespace', envir = globalenv(), inherits = FALSE)"))
        end
    end

    ## multinomial and dirichlet_multinomial (MGLM). The multinomial is checked
    # against its closed form: with only a group term the fitted composition of
    # each group is its pooled proportions, so the estimate is a difference of
    # pooled log ratios and its variance the sum of four reciprocal pooled
    # counts. The Dirichlet-multinomial has no closed form; it is checked
    # against stats::optim on a likelihood written out here from the
    # Dirichlet-multinomial density, with the covariance from stats::optimHess.
    @testset "Compositional configuration" begin
        for m in COMPOSITIONAL_METHODS
            @test DifferentialConfig(; method=m).method == m
            @test isnothing(DifferentialConfig(; method=m).mn_reference_taxon)
            @test isnothing(DifferentialConfig(; method=m, mn_reference_taxon="  ").mn_reference_taxon)
            @test DifferentialConfig(; method=" $(uppercase(m)) ", mn_reference_taxon=" Bacteroides ").mn_reference_taxon == "Bacteroides"
            @test_throws ArgumentError DifferentialConfig(; method=m, dispersion="glmGamPoi")
        end
        for m in ("nb_glm", "clr_welch")
            @test_throws ArgumentError DifferentialConfig(; method=m, mn_reference_taxon="Bacteroides")
            @test isnothing(DifferentialConfig(; method=m, mn_reference_taxon="").mn_reference_taxon)
        end
        SV = MetaManifold.Server
        for m in COMPOSITIONAL_METHODS
            @test isnothing(SV._config_value_error("analysis.differential.method", m))
        end
        @test isnothing(SV._config_value_error("analysis.differential.mn_reference_taxon", "Bacteroides"))
        @test isnothing(SV._config_value_error("analysis.differential.mn_reference_taxon", nothing))
        for bad in (1, 2.5, true, ["Bacteroides"])
            @test !isnothing(SV._config_value_error("analysis.differential.mn_reference_taxon", bad))
        end
        @test "MGLM" in first.(MetaManifold.RRuntime.REQUIRED_R_PACKAGES)
    end

    # Input refusals that happen before R is reached, so they hold on any machine.
    @testset "Compositional input refusals" begin
        g = ["A", "A", "A", "B", "B", "B"]
        s = ["s$i" for i in 1:6]
        kw = (; reference="A", contrast="B")
        cfg(m; ref=nothing) = DifferentialConfig(; method=m, mn_reference_taxon=ref)
        # The Dirichlet-multinomial needs 2 samples a group.
        @test_throws ArgumentError differential_abundance([5 6; 7 3; 9 4], s[1:3], ["p", "q"],
            ["A", "A", "B"]; kw..., config=cfg("dirichlet_multinomial"))
        # One taxon with reads in both groups is not a composition.
        @test_throws ArgumentError differential_abundance([5 0; 7 0; 9 0; 4 1; 3 2; 6 1], s, ["p", "q"], g;
            kw..., config=cfg("multinomial"))
        # Unknown, separated and filtered reference taxa are named, not replaced.
        x = [5 6 0; 7 3 0; 9 4 0; 4 8 3; 3 2 2; 6 1 4]
        for (ref, why) in (("nope", "not a taxon"), ("r", "no reads in any 'A' sample"))
            e = try
                differential_abundance(x, s, ["p", "q", "r"], g; kw..., config=cfg("multinomial"; ref))
                nothing
            catch err
                err
            end
            @test e isa ArgumentError && occursin(why, e.msg)
        end
        e = try
            differential_abundance(x, s, ["p", "q", "r"], g; kw...,
                config=DifferentialConfig("tss", 0.9; method="multinomial", mn_reference_taxon="r"))
            nothing
        catch err
            err
        end
        @test e isa ArgumentError && occursin("below min_prevalence", e.msg)
        # A sample whose reads are all in left-out taxa has no composition.
        e = try
            differential_abundance([5 6 0 0; 7 3 0 0; 0 0 0 9; 4 8 3 0; 3 2 2 0; 6 1 4 0], s, ["p", "q", "r", "u"], g;
                kw..., config=cfg("multinomial"))
            nothing
        catch err
            err
        end
        @test e isa ArgumentError && occursin("sample 's3' has no reads", e.msg)
        # Too many taxa for one fit is refused before R is asked.
        big = ones(Int, 6, MAX_COMPOSITIONAL_TAXA + 1)
        e = try
            differential_abundance(big, s, ["t$j" for j in axes(big, 2)], g; kw..., config=cfg("multinomial"))
            nothing
        catch err
            err
        end
        @test e isa ArgumentError && occursin("above the limit", e.msg)
    end

    # Issue #37's contract, applied to MGLM: in CI the compositional fits fail,
    # not skip, when the package is missing.
    HAVE_MGLM = HAVE_R && _r_has("MGLM")
    HAVE_MGLM || @info (get(ENV, "CI", "") == "true" ?
        "MGLM unavailable IN CI - the compositional fit tests FAIL" :
        "R or MGLM unavailable - the compositional fit tests are SKIPPED")
    _mglm_ready() = HAVE_MGLM || (get(ENV, "CI", "") == "true" ? (@test HAVE_MGLM; false) : (@test_skip HAVE_MGLM; false))

    @testset "multinomial matches its closed form" begin
        if _mglm_ready()
            warn0 = rcopy(R"getOption('warn')")
            y = [230 265 144 100 61; 238 239 166 77 80; 240 242 155 80 83; 221 263 165 71 80;
                 328 162 161 45 104; 347 152 152 46 103; 347 154 153 45 101; 303 148 163 37 149]
            g = [i <= 4 ? "A" : "B" for i in 1:8]
            taxa = ["t1", "t2", "t3", "t4", "t5"]
            for ref in (nothing, "t4")
                res = differential_abundance(y, ["s$i" for i in 1:8], taxa, g; reference="A", contrast="B",
                    config=DifferentialConfig(; method="multinomial", mn_reference_taxon=ref))
                r = something(ref, "t1")   # t1 has the most reads
                @test res["diagnostics"]["reference_taxon"] == r
                @test res["diagnostics"]["multinomial"]["fit"] == "closed form"
                @test !haskey(res["diagnostics"], "mglm")
                @test res["status"] == "ok"
                rk = findfirst(==(r), taxa)
                SA = vec(sum(y[1:4, :]; dims=1)); SB = vec(sum(y[5:8, :]; dims=1))
                byt = Dict(x["taxon"] => x for x in res["rows"])
                @test byt[r]["status"] == "reference" && isnothing(byt[r]["pvalue"]) && isnothing(byt[r]["padj"])
                for (j, t) in enumerate(taxa)
                    j == rk && continue
                    est = log(SB[j] / SB[rk]) - log(SA[j] / SA[rk])
                    se = sqrt(1 / SA[j] + 1 / SA[rk] + 1 / SB[j] + 1 / SB[rk])
                    @test byt[t]["status"] == "ok"
                    @test isapprox(byt[t]["estimate"], est; atol=1e-8)
                    @test isapprox(byt[t]["log2_fold_change"], est / log(2); atol=1e-8)
                    @test isapprox(byt[t]["standard_error"], se; rtol=1e-8)
                    @test byt[t]["statistic"] ≈ byt[t]["estimate"] / byt[t]["standard_error"]
                    z = byt[t]["statistic"]
                    @test byt[t]["pvalue"] ≈ rcopy(R"2 * pnorm(-abs($z))")
                end
                @test res["diagnostics"]["n_tested"] == 4
                @test res["effect"]["label"] == "log2 fold change of the ratio to $r"
                @test !haskey(res["diagnostics"], "overdispersion")
            end
            # MGLMreg.fit sets warn = -1 while it iterates; the caller's setting is back.
            @test rcopy(R"getOption('warn')") == warn0
        end
    end

    @testset "multinomial of two taxa matches its closed form" begin
        if _mglm_ready()
            # Two taxa are the smallest composition the method accepts. MGLM
            # 0.2.3 cannot fit a one-column multinomial response, so this is the
            # binomial GLM the two-taxon multinomial equals.
            y = [230 265; 238 239; 240 242; 221 263; 328 162; 347 152; 347 154; 303 148]
            g = [i <= 4 ? "A" : "B" for i in 1:8]
            SA = vec(sum(y[1:4, :]; dims=1)); SB = vec(sum(y[5:8, :]; dims=1))
            for (ref, r, j) in ((nothing, 1, 2), ("t2", 2, 1))   # t1 has the most reads
                res = differential_abundance(y, ["s$i" for i in 1:8], ["t1", "t2"], g; reference="A",
                    contrast="B", config=DifferentialConfig(; method="multinomial", mn_reference_taxon=ref))
                byt = Dict(x["taxon"] => x for x in res["rows"])
                @test res["status"] == "ok"
                @test byt["t$r"]["status"] == "reference"
                row = byt["t$j"]
                @test row["status"] == "ok"
                @test isapprox(row["estimate"], log(SB[j] / SB[r]) - log(SA[j] / SA[r]); atol=1e-8)
                @test isapprox(row["standard_error"], sqrt(1 / SA[j] + 1 / SA[r] + 1 / SB[j] + 1 / SB[r]); rtol=1e-8)
                # The multinomial log-likelihood at the pooled proportions.
                pA = SA ./ sum(SA); pB = SB ./ sum(SB)
                ll = sum(rcopy(R"dmultinom($(y[i, :]), prob = $(i <= 4 ? pA : pB), log = TRUE)") for i in 1:8)
                @test isapprox(res["diagnostics"]["multinomial"]["log_likelihood"], ll; atol=1e-8)
                @test res["diagnostics"]["n_tested"] == 1
            end
            # MGLM cannot fit a one-column multinomial response; `fit_mglm` fits
            # the binomial GLM it equals, and agrees with the closed form.
            num = fit_mglm(y, g; levels=("A", "B"), dist="MN")
            @test num.reason == ""
            @test isapprox(only(num.estimate), log(SB[1] / SB[2]) - log(SA[1] / SA[2]); atol=1e-8)
            @test isapprox(only(num.se), sqrt(sum(1 ./ SA) + sum(1 ./ SB)); rtol=1e-8)
        end
    end

    @testset "the closed-form multinomial agrees with MGLM's numerical fit" begin
        if _mglm_ready()
            # MGLM iterates to the same maximum the closed form writes down. The
            # tables are fixed draws with 3 to 6 taxa and unbalanced groups.
            tables = (
                ([230 265 144; 238 239 166; 240 242 155; 328 162 161; 347 152 152], ["A", "A", "A", "B", "B"]),
                ([12 40 7 90; 30 22 9 70; 8 31 14 77; 50 10 30 40; 44 12 25 61; 39 15 22 55],
                 ["A", "A", "A", "B", "B", "B"]),
                ([5 9 14 22 31 40; 7 8 12 25 30 41; 30 20 14 10 9 3; 28 22 15 12 8 5; 25 19 17 9 11 2],
                 ["A", "A", "B", "B", "B"]))
            for (y, g) in tables
                closed = fit_multinomial(y, g; levels=("A", "B"))
                num = fit_mglm(y, g; levels=("A", "B"), dist="MN")
                @test num.reason == ""
                @test all(isapprox.(closed.estimate, num.estimate; atol=1e-6))
                @test all(isapprox.(closed.se, num.se; rtol=1e-5))
                @test all(isapprox.(closed.pvalue, num.pvalue; atol=1e-6))
                @test isapprox(closed.loglik, num.loglik; atol=1e-6)
                @test closed.iterations == 0 && isempty(closed.warnings)
            end
        end
    end

    @testset "the multinomial reports overdispersion it cannot model" begin
        if HAVE_R
            pearson(y, g) = begin
                a = vec(sum(y[g .== "A", :]; dims=1)); b = vec(sum(y[g .== "B", :]; dims=1))
                sum((y[i, j] - sum(y[i, :]) * (g[i] == "A" ? a[j] / sum(a) : b[j] / sum(b)))^2 /
                    (sum(y[i, :]) * (g[i] == "A" ? a[j] / sum(a) : b[j] / sum(b)))
                    for i in axes(y, 1), j in axes(y, 2))
            end
            # Overdispersed counts (the Dirichlet-multinomial test's table:
            # concentrations about 30 and 12, so the variance is many times the
            # multinomial's at these read depths).
            y = [440 397 350 240 73; 315 382 364 397 42; 597 296 249 268 90; 618 295 318 242 27;
                 279 450 314 403 54; 246 255 457 184 358; 583 377 74 184 282; 190 239 185 578 308;
                 105 954 58 218 165; 295 713 255 163 74]
            g = [i <= 5 ? "A" : "B" for i in 1:10]
            res = differential_abundance(y, ["s$i" for i in 1:10], ["t$j" for j in 1:5], g;
                reference="A", contrast="B", config=DifferentialConfig(; method="multinomial"))
            d = res["diagnostics"]["multinomial"]
            # Columns are fitted with the reference (t1, most reads) last.
            yo = y[:, [2, 3, 4, 5, 1]]
            @test isapprox(d["pearson_chi2"], pearson(yo, g); rtol=1e-10)
            @test d["df"] == (10 - 2) * (5 - 1)
            @test d["dispersion_ratio"] ≈ d["pearson_chi2"] / d["df"]
            chi, df = d["pearson_chi2"], d["df"]
            @test d["dispersion_pvalue"] ≈ rcopy(R"pchisq($chi, $df, lower.tail = FALSE)")
            @test d["overdispersed"] && d["dispersion_ratio"] > 10
            for x in res["rows"]
                x["status"] == "ok" || continue
                # The statistics stand; the note says how far they are too small.
                @test occursin("standard error is about", x["note"]) && occursin("dirichlet_multinomial", x["note"])
                @test !isnothing(x["pvalue"])
            end
            # Counts that sampling alone explains are not flagged.
            y = [100 200 300 400; 98 205 296 401; 103 197 302 398; 101 199 299 401;
                 150 150 300 400; 149 152 298 401; 151 148 303 398; 152 149 299 400]
            g = [i <= 4 ? "A" : "B" for i in 1:8]
            res = differential_abundance(y, ["s$i" for i in 1:8], ["t$j" for j in 1:4], g;
                reference="A", contrast="B", config=DifferentialConfig(; method="multinomial"))
            d = res["diagnostics"]["multinomial"]
            @test !d["overdispersed"] && d["dispersion_ratio"] < 1
            @test all(x -> x["status"] != "ok" || x["note"] == "", res["rows"])
        end
    end

    @testset "A non-finite MGLM estimate fails its taxon alone" begin
        if _mglm_ready()
            # A fit can be usable as a whole and still hold one coefficient
            # that is not a number. MGLM does not produce one on demand, so the
            # fitted object is altered on its way back, as the glmGamPoi test
            # above alters an overdispersion. The Hessian is untouched, so every
            # other taxon keeps the answer of the unaltered fit.
            y = [440 397 350 240 73; 315 382 364 397 42; 597 296 249 268 90; 618 295 318 242 27;
                 279 450 314 403 54; 246 255 457 184 358; 583 377 74 184 282; 190 239 185 578 308;
                 105 954 58 218 165; 295 713 255 163 74]
            g = [i <= 5 ? "A" : "B" for i in 1:10]
            taxa = ["t1", "t2", "t3", "t4", "t5"]
            fit_it() = differential_abundance(y, ["s$i" for i in 1:10], taxa, g; reference="A",
                contrast="B", config=DifferentialConfig(; method="dirichlet_multinomial"))
            base = Dict(x["taxon"] => x for x in fit_it()["rows"])
            ref = only(t for t in taxa if base[t]["status"] == "reference")
            first_fitted = first(t for t in taxa if t != ref)   # column 1 of the fit
            rest = [t for t in taxa if t != ref && t != first_fitted]
            MetaManifold.RRuntime.with_r_lock() do
                reval(raw"""
                    test_original_mglm <- get("MGLMreg.fit", asNamespace("MGLM"))
                    test_estimate <- NaN
                    assignInNamespace("MGLMreg.fit", function(...) {
                        fit <- test_original_mglm(...)
                        fit@coefficients[2, 1] <- test_estimate
                        fit
                    }, ns="MGLM")
                """)
                try
                    # An infinite estimate has a Wald p-value of exactly 0, which
                    # would otherwise be reported as the strongest result of all.
                    for bad in (NaN, Inf, -Inf)
                        RCall.globalEnv[:test_estimate] = bad
                        res = fit_it()
                        byt = Dict(x["taxon"] => x for x in res["rows"])
                        @test byt[first_fitted]["status"] == "failed"
                        @test byt[first_fitted]["note"] ==
                              "MGLM returned a non-finite estimate, standard error or p-value"
                        for key in ("estimate", "log2_fold_change", "standard_error",
                                    "statistic", "pvalue", "padj")
                            @test isnothing(byt[first_fitted][key])
                        end
                        @test byt[ref]["status"] == "reference"
                        for t in rest
                            # An infinite coefficient also makes its group's total
                            # concentration infinite, which reads as no overdispersion,
                            # so the other rows may be marked boundary; they keep
                            # their statistics either way.
                            @test byt[t]["status"] in ("ok", "boundary")
                            @test isapprox(byt[t]["estimate"], base[t]["estimate"]; atol=1e-8)
                        end
                        # The adjustment is over the taxa that were tested.
                        tested = [byt[t] for t in rest]
                        @test [r["padj"] for r in tested] ≈ bh_adjust([r["pvalue"] for r in tested])
                        @test res["diagnostics"]["n_tested"] == length(rest)
                        @test res["diagnostics"]["n_failed"] == 1
                        @test res["status"] == "partial"
                        @test sum(length(t["x"]) for t in volcano_chart(res)["data"]) == length(rest)
                    end
                finally
                    reval(raw"""
                        assignInNamespace("MGLMreg.fit", test_original_mglm, ns="MGLM")
                        rm(test_original_mglm, test_estimate)
                    """)
                end
            end
            # With MGLM's own function back, the same counts fit completely.
            res = fit_it()
            @test res["status"] == "ok" && res["diagnostics"]["n_failed"] == 0
        end
    end

    @testset "dirichlet_multinomial matches an independent optimiser" begin
        if _mglm_ready()
            warn0 = rcopy(R"getOption('warn')")
            y = [440 397 350 240 73; 315 382 364 397 42; 597 296 249 268 90; 618 295 318 242 27;
                 279 450 314 403 54; 246 255 457 184 358; 583 377 74 184 282; 190 239 185 578 308;
                 105 954 58 218 165; 295 713 255 163 74]
            g = [i <= 5 ? "A" : "B" for i in 1:10]
            taxa = ["t1", "t2", "t3", "t4", "t5"]
            res = differential_abundance(y, ["s$i" for i in 1:10], taxa, g; reference="A", contrast="B",
                config=DifferentialConfig(; method="dirichlet_multinomial", mn_reference_taxon="t2"))
            @test res["status"] == "ok"
            @test res["diagnostics"]["mglm"]["distribution"] == "DM"
            # Each kind of MGLM warning is listed once, without its value.
            @test !any(w -> occursin(r"= [0-9]", w), res["diagnostics"]["mglm"]["warnings"])
            # Independent fit: alpha_ij = exp(b0_j + b1_j * B_i), parameters column-major.
            @rput y
            R"""
            da_t_X <- cbind(1, rep(c(0, 1), each = 5))
            da_t_nll <- function(th) {
              A <- exp(da_t_X %*% matrix(th, 2, ncol(y))); m <- rowSums(y); a0 <- rowSums(A)
              -sum(lgamma(a0) - lgamma(a0 + m) + rowSums(lgamma(y + A) - lgamma(A)))
            }
            da_t_pA <- colSums(y[1:5, ]) / sum(y[1:5, ]); da_t_pB <- colSums(y[6:10, ]) / sum(y[6:10, ])
            da_t_o <- optim(c(rbind(log(10 * da_t_pA), log(da_t_pB / da_t_pA))), da_t_nll, method = "BFGS",
                            control = list(maxit = 10000, reltol = 1e-15))
            da_t_V <- solve(optimHess(da_t_o$par, da_t_nll))
            da_t_B <- matrix(da_t_o$par, 2, ncol(y))
            da_t_ll <- -da_t_o$value + sum(lgamma(rowSums(y) + 1)) - sum(lgamma(y + 1))
            """
            @test rcopy(R"da_t_o$convergence") == 0
            B = rcopy(R"da_t_B"); V = rcopy(R"da_t_V"); ll = rcopy(R"da_t_ll")
            R"rm(list = ls(pattern = '^da_t_')); rm(y)"
            # MGLM's maximum is at least as high as the independent one.
            @test res["diagnostics"]["mglm"]["log_likelihood"] >= ll - 1e-6
            byt = Dict(x["taxon"] => x for x in res["rows"])
            @test byt["t2"]["status"] == "reference"
            r = 2 * 2
            for j in (1, 3, 4, 5)
                a = 2 * j
                @test isapprox(byt[taxa[j]]["estimate"], B[2, j] - B[2, 2]; atol=2e-3)
                @test isapprox(byt[taxa[j]]["standard_error"], sqrt(V[a, a] + V[r, r] - 2 * V[a, r]); rtol=2e-3)
            end
            od = res["diagnostics"]["overdispersion"]
            for (grp, a0) in (("A", sum(exp.(B[1, :]))), ("B", sum(exp.(B[1, :] .+ B[2, :]))))
                @test isapprox(od[grp]["alpha0"], a0; rtol=1e-2)
                @test od[grp]["theta"] ≈ 1 / (1 + od[grp]["alpha0"])
            end
            # These counts are overdispersed (concentrations 30 and 12), so no row is at a boundary.
            @test res["diagnostics"]["n_boundary"] == 0
            @test rcopy(R"getOption('warn')") == warn0
        end
    end

    @testset "Compositional fits: separation, boundary and refusal" begin
        if _mglm_ready()
            g = [i <= 4 ? "A" : "B" for i in 1:8]
            s = ["s$i" for i in 1:8]
            # Identical compositions in every sample: no overdispersion at all.
            flat = repeat([100 200 300 400 0 0], 8)
            flat[5:8, 5] .= 7            # t5 has reads only in B: complete separation
            res = differential_abundance(flat, s, ["t$j" for j in 1:6], g; reference="A", contrast="B",
                config=DifferentialConfig(; method="dirichlet_multinomial"))
            byt = Dict(x["taxon"] => x for x in res["rows"])
            @test byt["t4"]["status"] == "reference"
            @test byt["t5"]["status"] == "failed" && occursin("no reads in any 'A' sample", byt["t5"]["note"])
            @test byt["t6"]["status"] == "filtered" && isnothing(byt["t6"]["pvalue"])
            @test all(byt["t$j"]["status"] == "boundary" for j in 1:3)
            @test occursin("no overdispersion", byt["t1"]["note"])
            # At the boundary the log ratios are the multinomial ones, here exactly 0.
            @test all(abs(byt["t$j"]["estimate"]) < 1e-6 for j in 1:3)
            @test res["diagnostics"]["n_boundary"] == 3 && res["diagnostics"]["n_tested"] == 3
            @test res["diagnostics"]["n_taxa_in_composition"] == 4
            @test res["status"] == "partial"

            # Without MGLM the Dirichlet-multinomial refuses by name; nothing is
            # substituted. The multinomial has a closed form and does not need it.
            reval("""requireNamespace <- function(package, ...) {
                if (identical(package, "MGLM")) FALSE
                else base::requireNamespace(package, ...)
            }""")
            try
                mn = differential_abundance(flat, s, ["t$j" for j in 1:6], g; reference="A", contrast="B",
                    config=DifferentialConfig(; method="multinomial"))
                @test mn["diagnostics"]["n_tested"] == 3
                e = try
                    differential_abundance(flat, s, ["t$j" for j in 1:6], g; reference="A", contrast="B",
                        config=DifferentialConfig(; method="dirichlet_multinomial"))
                    nothing
                catch err
                    err
                end
                @test e isa MGLMUnavailable
                @test occursin("renv::restore()", sprint(showerror, e))
                _da_fixture() do
                    root = MetaManifold.Server.ServerState._root[]
                    write(joinpath(root, "data", "studyD", "pipeline.yml"),
                          "analysis:\n  differential:\n    method: dirichlet_multinomial\n")
                    r = _da_post("studyD", Dict("runs" => [Dict("run" => "runA"), Dict("run" => "runB")],
                                                "table" => "merged", "rank" => "Genus"))
                    body = JSON3.read(String(r.body))
                    @test r.status == 503 && body.error == "r_unavailable" && occursin("MGLM", body.message)
                end
            finally
                reval("rm(requireNamespace)")
            end
        end
    end

    # The boundary wording depends on how many groups are flat. Both tables are
    # fixed draws: multinomial counts (both flat), and multinomial counts in A
    # with Dirichlet-multinomial counts in B (one flat).
    @testset "dirichlet_multinomial at the boundary: one group or both" begin
        if _mglm_ready()
            closed(y, h, r) = begin
                SA = vec(sum(y[1:h, :]; dims=1)); SB = vec(sum(y[h+1:end, :]; dims=1))
                ([log(SB[j] / SB[r]) - log(SA[j] / SA[r]) for j in axes(y, 2) if j != r],
                 [sqrt(1 / SA[j] + 1 / SA[r] + 1 / SB[j] + 1 / SB[r]) for j in axes(y, 2) if j != r])
            end
            fit(y, g) = differential_abundance(y, ["s$i" for i in axes(y, 1)], ["t1", "t2", "t3", "t4"], g;
                reference="A", contrast="B",
                config=DifferentialConfig(; method="dirichlet_multinomial", mn_reference_taxon="t4"))
            rowsof(res) = [Dict(x["taxon"] => x for x in res["rows"])["t$j"] for j in 1:3]

            both = [106 201 311 382; 106 202 313 379; 107 190 302 401; 108 196 304 392;
                    117 181 296 406; 86 194 327 393; 109 185 303 403; 92 181 311 416]
            res = fit(both, [i <= 4 ? "A" : "B" for i in 1:8])
            est, se = closed(both, 4, 4)
            rs = rowsof(res)
            @test all(r -> r["status"] == "boundary", rs)
            @test all(r -> occursin("'A' and 'B'", r["note"]) && occursin("equals the multinomial", r["note"]), rs)
            # Both groups flat: the contrasts are the multinomial ones, and their
            # standard errors are no smaller and at most 1% larger.
            @test all(isapprox(rs[k]["estimate"], est[k]; atol=1e-4) for k in 1:3)
            @test all(1 <= rs[k]["standard_error"] / se[k] < 1.01 for k in 1:3)

            one = [144 316 448 592; 167 299 459 575; 150 290 469 591; 140 289 454 617; 156 319 459 566;
                   263 201 736 300; 658 216 357 269; 139 402 330 629; 773 164 340 223; 569 372 190 369]
            res = fit(one, [i <= 5 ? "A" : "B" for i in 1:10])
            est, se = closed(one, 5, 4)
            rs = rowsof(res)
            @test res["diagnostics"]["overdispersion"]["A"]["theta"] < res["diagnostics"]["overdispersion"]["B"]["theta"]
            @test all(r -> r["status"] == "boundary", rs)
            # One group flat: the estimate stands, but it is not the multinomial's,
            # and the note says so instead of pointing to the multinomial.
            @test all(r -> occursin("in 'A'", r["note"]) && occursin("'B' is overdispersed", r["note"]) &&
                           !occursin("equals the multinomial", r["note"]), rs)
            @test maximum(abs(rs[k]["estimate"] - est[k]) for k in 1:3) > 0.03
            @test all(rs[k]["standard_error"] > 3 * se[k] for k in 1:3)
        end
    end

    @testset "Route: compositional models selected by the study config" begin
        _da_fixture() do
            root = MetaManifold.Server.ServerState._root[]
            cfgfile = joinpath(root, "data", "studyD", "pipeline.yml")
            post() = _da_post("studyD", Dict("runs" => [Dict("run" => "runA"), Dict("run" => "runB")],
                                             "table" => "merged", "rank" => "Genus"))
            write(cfgfile, "analysis:\n  differential:\n    method: multinomial\n")
            r = post()
            body = JSON3.read(String(r.body))
            if !HAVE_R
                @test_skip r.status == 200
            else
                @test r.status == 200
                # Flat has the most reads (238), so it is the reference.
                @test body.diagnostics.reference_taxon == "Flat"
                @test body.config.method == "multinomial" && body.config.mn_reference_taxon === nothing
                @test isempty(body.size_factors)
                byt = Dict(String(x.taxon) => x for x in body.rows)
                @test byt["Flat"].status == "reference"
                @test byt["Up"].log2_fold_change > 0 && byt["Down"].log2_fold_change < 0
                @test occursin("ratio to Flat", body.figure.layout.xaxis.title)
            end
            write(cfgfile, "analysis:\n  differential:\n    method: multinomial\n    mn_reference_taxon: Down\n")
            r = post()
            body = JSON3.read(String(r.body))
            if HAVE_MGLM
                @test r.status == 200
                @test body.diagnostics.reference_taxon == "Down" && body.config.mn_reference_taxon == "Down"
            end
            # These few reads show no overdispersion, so the Dirichlet concentration
            # runs off and MGLM refuses the fit as a saddle point. The refusal stands,
            # names the boundary and points to the multinomial.
            write(cfgfile, "analysis:\n  differential:\n    method: dirichlet_multinomial\n")
            r = post()
            body = JSON3.read(String(r.body))
            if HAVE_MGLM
                @test r.status == 422 && body.error == "no_taxon_fitted"
                @test occursin("saddle point", body.message) && occursin("use method multinomial", body.message)
            end
            # A reference that is not text, or one for a method without a reference, is a 400.
            for yml in ("method: multinomial\n    mn_reference_taxon: 3\n",
                        "method: nb_glm\n    mn_reference_taxon: Up\n")
                write(cfgfile, "analysis:\n  differential:\n    $yml")
                r = post()
                @test r.status == 400 && JSON3.read(String(r.body)).error == "invalid_config"
            end
            # A reference that is not in the table is invalid input.
            write(cfgfile, "analysis:\n  differential:\n    method: multinomial\n    mn_reference_taxon: Nope\n")
            r = post()
            @test r.status == 400 && JSON3.read(String(r.body)).error == "invalid_input"
        end
    end
end
