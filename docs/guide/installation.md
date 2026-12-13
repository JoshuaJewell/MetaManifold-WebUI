<!-- SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell -->
<!-- SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk> -->
<!-- SPDX-License-Identifier: CC-BY-SA-4.0 -->

# Installation and deployment

## Prerequisites

- **Julia** 1.12 (installed by `install.sh` if missing, and pinned to the Manifest version for this directory)
- **R** >= 4.0 (required for the DADA2 stage and NMDS/PERMANOVA analysis)
  - Ubuntu/Debian: `sudo apt install r-base`
  - macOS: `brew install r` or [CRAN package](https://cran.r-project.org/bin/macosx/)
- **bun** builds the frontend. The installer uses a bun on PATH at the version pinned in `config/defaults/tool_versions.yml`, or downloads that release into `bin/`.

## Installation

```bash
git clone https://github.com/JoshuaJewell/MetaManifold-WebUI.git
cd MetaManifold-WebUI
bash install.sh
```

`install.sh` installs Julia (via juliaup) if missing, checks for R, then hands
off to `install.jl`, which installs the Julia dependencies, locates or downloads
each external tool (cutadapt, FastQC, MultiQC, vsearch, cd-hit-est, and the
phylogeny tools MAFFT, trimAl, IQ-TREE, RAxML and gappa), and reproduces the R
environment from `renv.lock`. It ends with a summary listing every dependency as
`OK`, `SKIPPED`, or `ACTION NEEDED`. Tool paths can be set in
`config/tools.yml`. MAFFT, IQ-TREE and RAxML can be skipped on a machine that
sends those stages to a server (see
[Threads and remote execution](configuration.md#threads-and-remote-execution-top-level-of-pipelineyml)).

Installing R and the system `-dev` headers the R packages compile against needs
root. If R is missing, the installer stops and prints how to install it. If
headers are missing, the summary prints the command that installs them; run it
and rerun `install.sh`.

To update:
```bash
bash install.sh --update
```

### Reproducing the R environment

The R-side dependencies (DADA2, vegan, and their transitive packages) are
pinned with [`renv`](https://rstudio.github.io/renv/); `renv.lock` is the source
of truth and the committed `.Rprofile` activates the project-local library on
any `R`/`Rscript` invocation from the repository root. `install.sh` runs the
restore; to run it by hand:

```bash
Rscript -e 'renv::restore(prompt = FALSE)'
```

To add or upgrade a package, install it inside the project
(`renv::install(...)`) and record the change with `renv::snapshot()`.

### Tool paths

`install.sh` generates `config/tools.yml`, one local path per tool:

```yaml
vsearch:
  path: "/home/user/software/vsearch"
```

`config/defaults/tools.yml` contains the full config format. Stages that run on a
server are configured in the `remote` block of `pipeline.yml`.

## Running the server

| Environment variable      | Default           | Description   |
| ------------------------- | ----------------- | ------------- |
| `JULIA_METAMANIFOLD_PORT` | `8080`            | Server port   |
| `JULIA_METAMANIFOLD_ROOT` | working directory | Project root  |
| `JULIA_THREADS`           | `8`               | Julia threads |
| `JULIA_METAMANIFOLD_ALLOWED_ORIGINS` | none | Extra browser origins allowed to call the API, comma-separated (the server's own origin and the Vite dev server at `localhost:5173` are always allowed) |

Or run the Julia server directly:

```bash
julia --project=. scripts/serve.jl
```

The server is part of the `MetaManifold` package, so the first start after an
install or a source change compiles the package. That compile runs a workload of
the requests a first page visit makes, which takes a few minutes and caches
their native code. While developing, skip the workload with a
`LocalPreferences.toml` (git-ignored) in the repository root:

```toml
[MetaManifold]
precompile_workload = false
```

The server then makes those requests itself in the background as it starts, so the first page visit does not wait on compilation.

## Deployment

### Local (single machine)

```bash
bash start.sh
```

Open `http://localhost:8080`. The backend serves the frontend.

### Split deployment (frontend and API on different origins)

To serve the frontend from a different address than the API, set `apiBase` in
`frontend/public/config.json` to the API's address, and list the frontend's
address when starting the server:

```bash
JULIA_METAMANIFOLD_ALLOWED_ORIGINS=https://frontend.example bash start.sh
```

The server accepts browser requests from its own origin (`http://localhost:<port>`
and `http://127.0.0.1:<port>`), from the Vite dev server (`localhost:5173`), and
from the origins listed in `JULIA_METAMANIFOLD_ALLOWED_ORIGINS`, separated by
commas. An origin has to match exactly, scheme and port included:
`https://frontend.example` does not cover `http://frontend.example` or
`https://frontend.example:8443`. A page on any other origin gets
`403 Forbidden: origin not allowed` on every request that carries an `Origin`
header, which is every write and every cross-origin read.

This also applies to an SSH tunnel on a different local port (e.g.
`http://localhost:9000`): the browser's origin is then `http://localhost:9000`,
not the server's `http://localhost:8080`, so start the server with
`JULIA_METAMANIFOLD_ALLOWED_ORIGINS=http://localhost:9000`.

### Sharing an instance

The server has no login and no user accounts. Anyone who can reach its port can
use it as you. That is by design: it is built for one person, or for a group
that already trusts each other. Sharing means putting something in front of it
that decides who gets to reach it.

Through the web API, a client can start and cancel pipeline jobs, create and
delete studies and runs, change the pipeline configuration (including
`remote.host`, the server your SSH-backed stages connect to), start reference
database downloads, and read every file under the project's run outputs. The
pipeline runs as the user who started the server, and the SSH stages use that
user's keys. File serving is confined to the projects directory.

**Keep it on loopback.** `start.sh` and `scripts/serve.jl` start the server on
`127.0.0.1`. There is no environment variable for the bind address, so the
default is what you get from the documented commands. On a loopback bind the
server also rejects any request whose `Host` header, port aside, is not
`localhost`, `127.0.0.1` or `[::1]` (`403 Forbidden: unexpected Host`). A
request with no `Host` header at all is let through.

#### One person on another machine: SSH port forward

Forward the server's port to the other machine and open it there:

```bash
ssh -L 8080:127.0.0.1:8080 user@analysis-host
```

Then browse to `http://localhost:8080` on the machine you ran `ssh` from.
Keeping the local and remote port the same (8080 is the default
`JULIA_METAMANIFOLD_PORT`) means the browser's origin matches the server's own,
so no extra configuration is needed. If you forward to a different local port,
set `JULIA_METAMANIFOLD_ALLOWED_ORIGINS` as described under [Split
deployment](#split-deployment-frontend-and-api-on-different-origins).

#### A small trusted group: VPN or authenticating proxy

A VPN such as WireGuard or Tailscale gives each person a private route to the
machine without exposing a public port. The server still binds to loopback, so
each person reaches it through an SSH forward over the VPN, or you put a reverse
proxy on the VPN interface as below. Membership of the VPN is then the access
control.

If you would rather have a login page, put a reverse proxy in front that adds
authentication and TLS. A minimal Caddy example, with the server on its default
port:

```caddyfile
metamanifold.example.org {
	basic_auth {
		# generate the hash with: caddy hash-password
		alice <hashed-password>
	}
	reverse_proxy 127.0.0.1:8080 {
		header_up Host {upstream_hostport}
		flush_interval -1
	}
}
```

Start the server with the proxy's public origin allowed:

```bash
JULIA_METAMANIFOLD_ALLOWED_ORIGINS=https://metamanifold.example.org bash start.sh
```

The proxy has to cooperate with three things the app does:

- **Host.** The server refuses a `Host` header that is not loopback, so the
  proxy must send one. `header_up Host {upstream_hostport}` does that.
- **Origin.** Browsers send `Origin: https://metamanifold.example.org` on
  writes. The server rejects any origin not in
  `JULIA_METAMANIFOLD_ALLOWED_ORIGINS`, compared after lowercasing and
  dropping a trailing `/`, otherwise exactly, including scheme and port. Its
  own loopback origins (`http://localhost:<port>`, `http://127.0.0.1:<port>`)
  and the Vite dev server's (`http://localhost:5173`,
  `http://127.0.0.1:5173`) are always allowed as well.
- **Streaming.** Progress and job updates arrive over server-sent events at
  `/api/v1/events`, not websockets, so the proxy needs no websocket support. It
  must not buffer that response, and its idle timeout has to exceed the 15
  seconds between the server's keepalive comments. The server sends
  `X-Accel-Buffering: no` and `Cache-Control: no-cache` on that endpoint, which
  nginx honours; `flush_interval -1` is the equivalent explicit setting in
  Caddy.

#### Do not expose it to the internet

Do not publish the port, forward it on a router, or run the server on a
non-loopback address on a machine with a public address. With no authentication,
anyone who finds it can run jobs on your machine with your CPU time and your SSH
credentials, change or delete your studies, and download your sequencing outputs
and results. The `Host` and `Origin` checks stop other websites from driving a
local instance through your browser. They do not stop someone who connects
directly and sends whatever headers they like.
