# SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
# SPDX-License-Identifier: AGPL-3.0-or-later

# A phylogeny workflow whose status file says "running" when no job is running
# (the server stopped between "running" and "done") is shown, and recorded, as failed.
using MetaManifold
SV = MetaManifold.Server

_pi_request(method, path, body="") =
    SV.Oxygen.internalrequest(SV.HTTP.Request(method, path,
        ["Host" => "127.0.0.1:8080", "Content-Type" => "application/json"], body);
        middleware=SV._MIDDLEWARE)

@testset "Interrupted phylogeny run is not shown running for ever" begin
    tmp = mktempdir()
    old_root = SV.ServerState._root[]
    old_host, old_port = SV._bound_host[], SV._bound_port[]
    SV.ServerState.set_root!(tmp)
    SV._bound_host[] = "127.0.0.1"; SV._bound_port[] = 8080
    mkpath(joinpath(tmp, "data")); mkpath(joinpath(tmp, "config", "defaults"))
    cp(joinpath(pkgdir(MetaManifold), "config", "defaults", "pipeline.yml"),
       joinpath(tmp, "config", "defaults", "pipeline.yml"))
    try
        r = _pi_request("POST", "/api/v1/reference-trees", """{"name":"Ref"}""")
        @test r.status == 200
        id = String(SV.JSON3.read(r.body).id)
        dir = SV._ref_dir(id)
        # What run_workflow leaves on disk when the process dies mid-step.
        SV.Phylo._update_status!(dir, st -> begin
            st["state"] = "running"; st["started"] = "2026-01-01T00:00:00Z"
            st["steps"] = Dict{String,Any}("align" => Dict{String,Any}("state" => "running"),
                                           "tree"  => Dict{String,Any}("state" => "pending"))
        end)
        # A folder that cannot be written (read-only mount, full disk) must not
        # break the listing: the stored state is shown until it can be recorded.
        if Sys.isunix() && ccall(:geteuid, Cuint, ()) != 0
            chmod(dir, 0o555)
            try
                r = _pi_request("GET", "/api/v1/reference-trees")
                @test r.status == 200
                @test r.status == 200 && String(only(SV.JSON3.read(r.body)).state) == "running"
            finally
                chmod(dir, 0o755)
            end
        end
        # The first request after the folder is writable again is the detail page: its
        # state and its steps must agree.
        detail = SV.JSON3.read(_pi_request("GET", "/api/v1/reference-trees/$id").body)
        @test String(detail.state) == "failed"
        @test String(detail.status.state) == "failed"
        list = SV.JSON3.read(_pi_request("GET", "/api/v1/reference-trees").body)
        @test String(only(list).state) == "failed"
        st = SV.Phylo.read_status(dir)
        @test st["state"] == "failed"
        @test occursin("interrupted", st["error"])
        @test st["steps"]["align"]["state"] == "failed"

        # A live job still shows running, and its status file is left alone.
        gate = Channel{Nothing}(1)
        SV.Phylo._update_status!(dir, st -> (st["state"] = "running"; delete!(st, "error")))
        job = SV._submit_phylo(() -> take!(gate), "ref:$id")
        @test SV._state(dir, "ref:$id") == "running"
        @test SV.Phylo.read_status(dir)["state"] == "running"
        put!(gate, nothing)
        @test timedwait(() -> lock(() -> SV.JobQueue._is_settled(job), SV.JobQueue._jobs_lock), 30.0) === :ok
    finally
        SV.ServerState.set_root!(old_root)
        SV._bound_host[], SV._bound_port[] = old_host, old_port
        rm(tmp; recursive=true, force=true)
    end
end
