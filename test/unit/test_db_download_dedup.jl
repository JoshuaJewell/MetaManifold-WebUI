# SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
# SPDX-License-Identifier: AGPL-3.0-or-later

# A second "Download" for a database whose download is still running joins that
# job instead of starting a second transfer of the same file.
using MetaManifold, Sockets
SV = MetaManifold.Server
JQ_dd = MetaManifold.Server.JobQueue

_dd_request(method, path, body="") =
    SV.Oxygen.internalrequest(SV.HTTP.Request(method, path,
        ["Host" => "127.0.0.1:8080", "Content-Type" => "application/json"], body);
        middleware=SV._MIDDLEWARE)

@testset "Database download is not started twice" begin
    tmp = mktempdir()
    old_root = SV.ServerState._root[]
    old_host, old_port = SV._bound_host[], SV._bound_port[]
    SV.ServerState.set_root!(tmp)
    SV._bound_host[] = "127.0.0.1"; SV._bound_port[] = 8080
    mkpath(joinpath(tmp, "data")); mkpath(joinpath(tmp, "config"))
    # A server that accepts the connection and never answers: the download hangs
    # until it is cancelled, like a large file on a slow link.
    port, server = listenany(ip"127.0.0.1", 20000)
    conns = Any[]
    acceptor = @async try
        while true; push!(conns, accept(server)); end
    catch
    end
    write(joinpath(tmp, "config", "databases.yml"), """
        databases:
          dir: $(joinpath(tmp, "databases"))
          slowdb:
            label: Slow
            dada2:
              uri: http://127.0.0.1:$(port)/slow.fasta.gz
        """)
    ids = String[]
    try
        r1 = _dd_request("POST", "/api/v1/databases/slowdb/download")
        r2 = _dd_request("POST", "/api/v1/databases/slowdb/download")
        @test r1.status == 200
        @test r2.status == 200
        id1 = String(SV.JSON3.read(r1.body).id); id2 = String(SV.JSON3.read(r2.body).id)
        append!(ids, [id1, id2])
        @test id1 == id2
        @test count(j -> j.type == "db_download" && !JQ_dd._is_settled(j), JQ_dd.list_jobs()) == 1

        # Once that job has settled, a new request starts a new download.
        JQ_dd.cancel_job!(id1)
        @test timedwait(() -> lock(() -> JQ_dd._is_settled(JQ_dd.get_job(id1)), JQ_dd._jobs_lock), 60.0) === :ok
        r3 = _dd_request("POST", "/api/v1/databases/slowdb/download")
        id3 = String(SV.JSON3.read(r3.body).id); push!(ids, id3)
        @test id3 != id1
    finally
        for id in unique(ids)
            JQ_dd.cancel_job!(id)
            timedwait(() -> (j = JQ_dd.get_job(id); isnothing(j) || lock(() -> JQ_dd._is_settled(j), JQ_dd._jobs_lock)), 60.0)
        end
        close(server); foreach(c -> try close(c) catch end, conns)
        SV.ServerState.set_root!(old_root)
        SV._bound_host[], SV._bound_port[] = old_host, old_port
        rm(tmp; recursive=true, force=true)
    end
end
