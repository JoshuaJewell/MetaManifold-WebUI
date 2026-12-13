# SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
# SPDX-License-Identifier: AGPL-3.0-or-later

# An exception thrown inside a route handler gets the response its type is meant
# to get: a busy R runtime is a 503 "r_busy", a BadRequest a 400. Oxygen's
# serializer catches handler exceptions before the app middleware sees them.
using MetaManifold
SV = MetaManifold.Server

@testset "Route exceptions are mapped" begin
    old_root = SV.ServerState._root[]
    old_host, old_port = SV._bound_host[], SV._bound_port[]
    tmp = mktempdir()
    SV.ServerState.set_root!(tmp)
    SV._bound_host[] = "127.0.0.1"; SV._bound_port[] = 8080
    # Two routes that only throw, standing in for any handler that does.
    SV.Oxygen.route(["GET"], "/api/v1/__test_r_busy",
                    req -> throw(MetaManifold.RRuntime.RBusyError(1.0)))
    SV.Oxygen.route(["GET"], "/api/v1/__test_bad_request",
                    req -> throw(SV.BadRequest("a test's bad input")))
    get(p) = SV.Oxygen.internalrequest(SV.HTTP.Request("GET", p, ["Host" => "127.0.0.1:8080"]);
                                       middleware=SV._MIDDLEWARE)
    try
        r = get("/api/v1/__test_r_busy")
        @test r.status == 503
        @test SV.JSON3.read(r.body).error == "r_busy"
        r = get("/api/v1/__test_bad_request")
        @test r.status == 400
        b = SV.JSON3.read(r.body)
        @test b.error == "bad_request"
        @test b.message == "a test's bad input"
        # Anything else is still a plain 500.
        SV.Oxygen.route(["GET"], "/api/v1/__test_other", req -> error("boom"))
        @test get("/api/v1/__test_other").status == 500
    finally
        SV.ServerState.set_root!(old_root)
        SV._bound_host[], SV._bound_port[] = old_host, old_port
        rm(tmp; recursive=true, force=true)
    end
end
