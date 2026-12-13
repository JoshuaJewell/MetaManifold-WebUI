# SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
# SPDX-License-Identifier: AGPL-3.0-or-later

# A report index that cannot be read is not overwritten by the next edit.
using MetaManifold
SV = MetaManifold.Server

_ri_request(method, path, body=""; ctype="application/json") =
    SV.Oxygen.internalrequest(SV.HTTP.Request(method, path,
        ["Host" => "127.0.0.1:8080", "Content-Type" => ctype], body);
        middleware=SV._MIDDLEWARE)

@testset "Unreadable report index is left alone" begin
    tmp = mktempdir()
    old_root = SV.ServerState._root[]
    old_host, old_port = SV._bound_host[], SV._bound_port[]
    SV.ServerState.set_root!(tmp)
    SV._bound_host[] = "127.0.0.1"; SV._bound_port[] = 8080
    mkpath(joinpath(tmp, "data", "StudyR", "run1"))
    try
        add(title) = _ri_request("POST", "/api/v1/studies/StudyR/report?kind=table&ext=.txt&title=$title", "x";
                                 ctype="text/plain")
        @test add("one").status == 200
        @test add("two").status == 200
        idx = joinpath(tmp, "projects", "StudyR", "report", "items.json")
        good = read(idx, String)
        ids = [String(it.id) for it in SV.JSON3.read(good)]

        @testset "damaged between the study check and the edit" begin
            write(idx, good[1:end-5])
            @test_throws ErrorException SV._report_edit(items -> push!(items, Dict{String,Any}()), "StudyR")
            @test read(idx, String) == good[1:end-5]
            write(idx, good)
        end

        @testset "a folder named items.json is not replaced" begin
            rm(idx); mkdir(idx); write(joinpath(idx, "keep"), "x")
            @test add("three").status == 500
            @test isfile(joinpath(idx, "keep"))
            rm(idx; recursive=true, force=true); write(idx, good)
        end

        for (label, damaged) in (("torn", good[1:end-5]), ("not a list", "{\"a\": 1}"),
                                 ("items without fields", "[{}]"))
            @testset "$label" begin
                write(idx, damaged)
                files_before = sort(readdir(dirname(idx)))
                r = _ri_request("GET", "/api/v1/studies/StudyR/report")
                @test r.status == 500
                @test occursin("items.json", String(copy(r.body)))
                @test add("three").status == 500
                @test _ri_request("PATCH", "/api/v1/studies/StudyR/report/$(ids[1])", """{"title":"x"}""").status == 500
                @test _ri_request("DELETE", "/api/v1/studies/StudyR/report/$(ids[2])").status == 500
                @test _ri_request("PUT", "/api/v1/studies/StudyR/report/order", """{"ids":[]}""").status == 500
                # Nothing was rewritten, added or removed.
                @test read(idx, String) == damaged
                @test sort(readdir(dirname(idx))) == files_before
            end
        end

        write(idx, good)
        @test length(SV.JSON3.read(_ri_request("GET", "/api/v1/studies/StudyR/report").body)) == 2
        rm(idx)
        @test _ri_request("GET", "/api/v1/studies/StudyR/report").status == 200
    finally
        SV.ServerState.set_root!(old_root)
        SV._bound_host[], SV._bound_port[] = old_host, old_port
        rm(tmp; recursive=true, force=true)
    end
end
