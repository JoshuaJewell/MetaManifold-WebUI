<!-- SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell -->
<!-- SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk> -->
<!-- SPDX-License-Identifier: CC-BY-SA-4.0 -->

# Contributing to MetaManifold

This file sets out what a pull request must look like, how licensing and credit
work, and which design decisions are settled. Pull requests that miss the
requirements under [Pull requests](#pull-requests) are closed without review.

## Scope

MetaManifold is an amplicon metabarcoding pipeline with a web interface.
Features that serve another project's research, and dependencies on packages
the contributor maintains, belong in a fork unless they are registered,
independently useful, and agreed in an issue first.

## Issues

Issues track defects and features in this repository. Raise issues about a fork's
own code on that fork. Search the existing issues before opening one.

A bug report needs the command or steps you ran, what you expected, what
happened, and the Julia, R and browser versions involved.

To change an architectural decision, open an issue describing the change before
writing any code.

## Pull requests

Each requirement is checked before the code is read.

1. **Branch from the current `main`.** The merge base of your branch and `main`
   must be the tip of `main`. Check before pushing:

   ```
   gh api repos/JoshuaJewell/MetaManifold-WebUI/compare/main...<head-sha> \
     --jq '{behind_by, merge_base: .merge_base_commit.sha}'
   ```

   `behind_by` must be `0`. Rebase when it is not.
2. **No merge commits,** whether from this repository's `main` or a fork's, and
   no automated conflict-resolution commits. A branch that cannot be re-applied
   cleanly on top of `main` is not ready.
3. **Sign every commit.** Each commit must show as Verified on GitHub, signed
   with a GPG, SSH or S/MIME key registered to your account. Check before
   pushing:

   ```
   git log --format='%h %G? %s' main..HEAD
   ```

   `N` means unsigned. (`E` usually means your local git cannot check the
   signature, for example SSH signing without `gpg.ssh.allowedSignersFile`;
   GitHub's Verified badge is what counts.) Unsigned commits are re-signed with
   `git rebase --exec 'git commit --amend --no-edit -S' main`.
4. **One logical change per PR.**
5. **CI must run and pass.** A PR with no reported checks is not reviewed.
6. **Write the description:** what the change does, the issues it closes, how to
   run its tests, what it leaves out, and the Julia, R and bun versions you tested
   with.
7. **No generated or vendored files:** build output, `node_modules`, downloaded
   tool archives, or lockfile changes the work does not need. When a lockfile
   change is needed, the description says why.
8. **Merging is by fast-forward only.** The commits on your branch are the
   commits that land on `main`, unchanged: nothing is squashed or rebased on
   merge, so every commit must build, pass the tests and carry a message that
   stands on its own. Once review has started, add commits, and rebase only when
   asked to. If `main` moves before the merge, you will be asked to rebase onto
   it and re-sign. When two ready pull requests start from the same commit, the
   maintainer may instead rebase the second onto the first and sign it; you stay
   its author, and that pull request is then closed by hand rather than marked
   merged.

## Licence and copyright

Licensing is per file and follows the [REUSE](https://reuse.software) layout:

| Files | Licence |
|---|---|
| Server: `src/server`, `scripts/serve.jl` and the tests that exercise them | AGPL-3.0-or-later |
| Core, pipeline, analysis, frontend and tooling | MPL-2.0 |
| Documentation | CC BY-SA 4.0 |
| Lockfiles and generated manifests | CC0-1.0 |

`LICENSE` holds the AGPL, because the project as shipped is AGPL. The licence texts
are in `LICENSES/`. A contribution is offered under the licence for its path. Do
not add the MPL "Incompatible With Secondary Licenses" notice, since it prevents
combining a file with AGPL code.

In a contribution PR:

- give every new file `SPDX-FileCopyrightText` and `SPDX-License-Identifier` lines
  at the top, using the licence for its path. A file that cannot hold a comment
  goes in `REUSE.toml`. `reuse lint` must pass;
- keep the existing copyright lines, and add your own to any file you change. You
  keep the copyright in your work;
- leave `LICENSE`, `LICENSES/`, `CITATION.cff` and the licence and acknowledgement
  sections of `README.md` unchanged, and open an issue if one of them looks wrong;
- put third-party attributions, such as the DADA2 tutorial used under CC BY 4.0,
  in the acknowledgements section of `README.md`.

## Citation and authorship

The maintainer keeps `CITATION.cff`. Being added to its `authors` is an
authorship decision made by the maintainer, and owning copyright in a
contributed file does not confer it. To be considered for
authorship, say so in the PR description. Your copyright in your contributions is
unaffected by whether you are listed. Credit short of authorship goes in the
acknowledgements section of `README.md`.

## Settled decisions

A pull request does not reopen these. An issue can discuss them.

- **HTTP layer: Oxygen.jl,** pinned in `Manifest.toml`, with the server in
  `src/server/`. Genie, Stipple and other Julia web frameworks are out of scope,
  as is any second Julia web environment.
- **Frontend: React 18 and TypeScript,** built by Vite and managed with bun, in
  `frontend/`. There is one UI stack.
- **Statistics: R through RCall.** Every R package used is pinned in `renv.lock`.
  When a method needs a package missing from the lockfile, the code raises a clear
  error.
- **Storage: DuckDB,** through `src/core/duckdb_store.jl`.

## Statistics integrity

- Every number shown to a user is computed from their data. Placeholder and mock
  values have no place in an analysis path.
- When a method cannot run (a missing package, invalid input, a model that does
  not converge), raise an explicit error. Substituting a cheaper method, or
  returning an empty result that reads as a negative finding, is a defect.
- Tests compare computed values with known references.

## Toolchain and pins

- `config/defaults/tool_versions.yml` pins Julia, R, bun and the external tools,
  and `install.jl` and CI both install from it. The Julia version is repeated in
  the CI workflow. Change a pin by editing that file, and expect the change to be
  discussed.
- R packages are pinned in `renv.lock`.
- CI job names carry no version numbers, so that a pin change leaves required
  status checks intact.

Run the tests as CI does:

```
julia --project=. -t 2 test/runtests.jl --integration --server
cd frontend && bun run test
```

Local prerequisites for a full run: the pinned Julia from
`config/defaults/tool_versions.yml` (CI repeats the pin), and the R packages
from `renv.lock` — the root `.Rprofile` auto-activates renv, so `renv::restore()`
in the checkout installs them; `./install.sh` does the same plus the external
tools. The suite is gated to pass without them (live probes skip, or assert the
specified refusal when R is present but a lockfile package is missing), and
`test/runtests.jl` prints a notice naming what is missing; a machine without
them runs a reduced suite, not a failing one.

## Contributions written with coding agents

The same rules apply, and a named person answers for every line of the diff. A
commit may name a coding agent as its author or co-author, but the contributor
who submits the pull request commits and signs it, and answers for it as if they
had written it themselves.

## Getting help

Ask in an issue, or comment on an existing one.
