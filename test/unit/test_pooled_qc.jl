# SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
# SPDX-License-Identifier: MPL-2.0

# FastQC/MultiQC on a pooled run whose children hold files of one name. Stand-in
# fastqc and multiqc scripts write what the real tools would name their output.
using MetaManifold
using MetaManifold.Tools, MetaManifold.PipelineTypes

@testset "FastQC keeps every sample of a pooled run" begin
    tmp = mktempdir()
    try
        repo = joinpath(@__DIR__, "..", "..")
        cfg  = joinpath(tmp, "config")
        mkpath(joinpath(cfg, "defaults"))
        cp(joinpath(repo, "config", "defaults", "pipeline.yml"), joinpath(cfg, "defaults", "pipeline.yml"))
        bin = joinpath(tmp, "bin"); mkpath(bin)
        # fastqc FILE -o DIR ...: one report per input, named after the file.
        write(joinpath(bin, "fastqc"), """
            #!/bin/sh
            f=\$(basename "\$1"); f=\${f%.gz}; f=\${f%.fastq}
            mkdir -p "\$3/\${f}_fastqc"; echo "\$1" > "\$3/\${f}_fastqc.html"
            """)
        # Like MultiQC, which keeps an existing report and writes beside it unless -f is given.
        write(joinpath(bin, "multiqc"), """
            #!/bin/sh
            out="\$3"; name=multiqc_report.html
            case " \$* " in *" -f "*) ;; *) [ -e "\$out/\$name" ] && name=multiqc_report_1.html ;; esac
            ls "\$1" > "\$out/\$name"
            """)
        chmod(joinpath(bin, "fastqc"), 0o755); chmod(joinpath(bin, "multiqc"), 0o755)

        study  = joinpath(tmp, "data", "S")
        pooled = joinpath(study, "pool")
        children = [joinpath(pooled, "plate1"), joinpath(pooled, "plate2")]
        for c in children
            mkpath(c)
            for f in ("S1_L001_R1_001.fastq.gz", "S1_L001_R2_001.fastq.gz")
                write(joinpath(c, f), "reads of $(basename(c))")
            end
        end
        write(joinpath(pooled, "pipeline.yml"), "pool_children: true\n")
        proj = joinpath(tmp, "projects", "S", "pool"); mkpath(proj)
        ctx = ProjectCtx(proj, cfg, pooled, dirname(proj), study, children)

        Tools.multiqc(ctx; fastqc_bin=joinpath(bin, "fastqc"), multiqc_bin=joinpath(bin, "multiqc"))
        reports = filter(endswith("_fastqc.html"), readdir(joinpath(proj, "QC", "fastqc")))
        # Four input files, four reports: none overwrote another.
        @test length(reports) == 4
        # Each report names its plate, as the pipeline's sample names do.
        @test any(startswith("plate1_"), reports) && any(startswith("plate2_"), reports)
        @test isfile(joinpath(proj, "QC", "multiqc_report.html"))

        @testset "a report built before the links existed is rebuilt" begin
            qc = joinpath(proj, "QC")
            # What the earlier code left: one report per file name, no stamp.
            rm(joinpath(qc, ".pooled-names"); force=true)
            old = joinpath(qc, "fastqc", "S1_L001_R1_001_fastqc.html")
            write(old, "old")
            write(joinpath(qc, "multiqc_report.html"), "stale")
            Tools.multiqc(ctx; fastqc_bin=joinpath(bin, "fastqc"), multiqc_bin=joinpath(bin, "multiqc"))
            @test !isfile(old)
            @test length(filter(endswith("_fastqc.html"), readdir(joinpath(qc, "fastqc")))) == 4
            # The report itself is replaced, not written beside the old one.
            @test occursin("plate1_", read(joinpath(qc, "multiqc_report.html"), String))
            @test !isfile(joinpath(qc, "multiqc_report_1.html"))
        end

        @testset "a rebuild that fails keeps the earlier reports" begin
            qc = joinpath(proj, "QC")
            rm(joinpath(qc, ".pooled-names"); force=true)
            before = sort(readdir(joinpath(qc, "fastqc")))
            broken = joinpath(bin, "fastqc_broken")
            write(broken, "#!/bin/sh\nexit 1\n"); chmod(broken, 0o755)
            @test_throws Exception Tools.multiqc(ctx; fastqc_bin=broken, multiqc_bin=joinpath(bin, "multiqc"))
            @test sort(readdir(joinpath(qc, "fastqc"))) == before
            @test !ispath(joinpath(qc, "fastqc.previous"))
            @test !isfile(joinpath(qc, ".pooled-names"))
        end

        @testset "a thread count that is not a number never reaches the shell" begin
            marker = joinpath(tmp, "injected")
            write(joinpath(pooled, "pipeline.yml"),
                  "pool_children: true\nfastqc:\n  threads: \"1; touch $marker #\"\n")
            @test_throws Exception Tools.multiqc(ctx; fastqc_bin=joinpath(bin, "fastqc"), multiqc_bin=joinpath(bin, "multiqc"))
            @test !isfile(marker)
            write(joinpath(pooled, "pipeline.yml"), "pool_children: true\n")
        end

        @testset "relative project paths" begin
            # new_project's default directories are relative ("./data").
            cd(tmp) do
                p3 = joinpath("projects", "S", "pool_rel"); mkpath(p3)
                ctx3 = ProjectCtx(p3, relpath(cfg), relpath(pooled), dirname(p3), relpath(study), relpath.(children))
                # This stand-in, unlike the one above, opens its input.
                reader = joinpath(bin, "fastqc_reads")
                write(reader, "#!/bin/sh\ncat \"\$1\" > /dev/null\n")
                chmod(reader, 0o755)
                Tools.multiqc(ctx3; fastqc_bin=reader, multiqc_bin=joinpath(bin, "multiqc"))
                @test isfile(joinpath(p3, "QC", "multiqc_report.html"))
            end
        end

        @testset "an unpooled run reads its own folder directly" begin
            single = joinpath(study, "run_A"); mkpath(single)
            write(joinpath(single, "S1_R1.fastq.gz"), "r"); write(joinpath(single, "S1_R2.fastq.gz"), "r")
            p2 = joinpath(tmp, "projects", "S", "run_A"); mkpath(p2)
            ctx2 = ProjectCtx(p2, cfg, single, dirname(p2), study, [single])
            Tools.multiqc(ctx2; fastqc_bin=joinpath(bin, "fastqc"), multiqc_bin=joinpath(bin, "multiqc"))
            @test sort(filter(endswith("_fastqc.html"), readdir(joinpath(p2, "QC", "fastqc")))) ==
                  ["S1_R1_fastqc.html", "S1_R2_fastqc.html"]
            @test !isdir(joinpath(p2, "QC", "inputs"))
        end
    finally
        rm(tmp; recursive=true, force=true)
    end
end
