---
name: bioc-release-cycle
description: mesa's version cadence after Bioconductor acceptance — land work PRs under "# mesa (unreleased)", bump 1.1.z in its own PR, tag, then push main to upstream devel (git.bioconductor.org); 1.0.z fixes are cherry-picked to RELEASE_3_24. Use when bumping DESCRIPTION Version, renaming the NEWS.md unreleased heading, preparing a release, tag or Bioconductor push, or backporting a fix.
---

# mesa release cycle

Bioconductor builds a package again only when `Version:` rises, and it rejects four-part
versions such as `1.1.0.9000`. So every push to Bioconductor needs a new `x.y.z` version.
`main` always holds an `x.y.z` version.

> **Never bundle a version bump into a work PR.** A bump is always its own branch and its
> own PR. This is the single rule that matters most here.

## Version series

| Series | Branch on `upstream` | Where the work happens |
|---|---|---|
| `1.1.z` (odd minor) = devel | `devel` | `main` on GitHub |
| `1.0.z` (even minor) = release | `RELEASE_3_24` | a local branch (see Backports) |

Twice a year, the Bioconductor core team bumps `devel` to an even minor, creates the
`RELEASE_3_YY` branch, then bumps `devel` to the next odd minor. The next release is
`1.2.0` on `RELEASE_3_25`, and `devel` moves to `1.3.0`. After each release, merge
`upstream/devel` into `main` through a PR (`sync/bioc-devel`, as in #219), before the next
push. Check the Bioconductor "Git version control" and "Version numbering" pages first,
because they may change.

## The remote

`upstream` is Bioconductor's git server. Fetch works over HTTPS. A push needs an SSH key
registered in BiocCredentials, so set the push URL once:

```bash
git remote get-url upstream                       # https://git.bioconductor.org/packages/mesa
git remote set-url --push upstream git@git.bioconductor.org:packages/mesa
```

`BiocStaging/mesa` no longer exists. Never use it.

## Phase 1: the work

Each feature or fix PR targets `main`. It records its user-visible changes under the top
`# mesa (unreleased)` heading of `NEWS.md`, **in the same PR that makes the change**. If
that heading is missing (the last bump renamed it), add it above the newest version. See
the NEWS.md section of `AGENTS.md` for the bullet format. Do not touch `Version:`.

## Phase 2: the bump

**Parked findings are filed first.** Every finding under **Parked** in the merged PRs has
an issue (or is dropped as a duplicate) before the bump.

After the work PRs merge, branch `chore/bump-version-1.1.(z+1)` off `main`. **One commit**,
`chore(version): bump to 1.1.(z+1)`:

- `DESCRIPTION`: `1.1.z` → `1.1.(z+1)`
- `NEWS.md`: rename `# mesa (unreleased)` → `# mesa 1.1.(z+1)`
- Commit body: *"Bump DESCRIPTION Version and rename the NEWS.md unreleased heading to the
  1.1.(z+1) release."*

One bump per push to Bioconductor. One bump may cover several merged work PRs, but never
push the same version twice. Before committing, run the full check ladder (see
`bioc-check-ladder`) and fix any errors or warnings. Then **stop**: tell the human the
branch is ready. Tags (`v1.1.(z+1)`) are applied by the human after the merge.

## Phase 3: tag and push to Bioconductor

Once the bump PR merges, hand the human this checklist:

1. **Tag on GitHub.** `origin/main` is now the bump's squash commit.

   ```bash
   git fetch origin
   git tag -a v1.1.(z+1) origin/main -m "mesa 1.1.(z+1)"
   git push origin v1.1.(z+1)
   ```

   Pushing the tag starts the `release` workflow (`.github/workflows/release.yml`, about
   two hours). It checks the tag against `DESCRIPTION` and the top `NEWS.md` heading, runs
   the r-universe Bioconductor build, and publishes the GitHub Release. **Check the run
   succeeded before step 2**:

   ```bash
   gh run list --repo cruk-mi/mesa --workflow release.yml --branch v1.1.(z+1) --limit 1   # note the run ID
   gh run watch <run-id> --repo cruk-mi/mesa --exit-status
   gh release view v1.1.(z+1) --repo cruk-mi/mesa                     # tarball attached
   ```

   A failed run has published nothing. If a job failed for a transient reason (a runner or
   network error), re-run it: `gh run rerun <run-id> --repo cruk-mi/mesa --failed`.
   Otherwise re-tag. If `verify` fails, the tag is on the wrong commit or the bump is
   incomplete. If `runiverse` or `build` fails, fix it on `main` first. Then move the tag
   to the right commit (`git tag -f -a v1.1.(z+1) <commit> -m …` and
   `git push -f origin v1.1.(z+1)`), which starts a fresh run. Never move a tag while its
   run is still going: that run refuses to publish, and only the new one releases.

2. **Push to Bioconductor.** `devel` must be an ancestor of `main`, so this is a plain
   fast-forward. There is no local `devel` branch, so push `main`'s commit to it:

   ```bash
   git fetch upstream
   git merge-base --is-ancestor upstream/devel origin/main && echo fast-forward
   git log --oneline upstream/devel..origin/main      # the commits this push sends
   git push upstream origin/main:devel
   ```

   If `devel` is not an ancestor, Bioconductor's side has commits `main` lacks (often the
   core team's version bumps). Do not force. Merge `upstream/devel` into `main` through a
   `sync/bioc-devel` PR first. The new version starts a build. Its report appears on the
   Bioconductor build pages for `devel`, not on a GitHub issue.

3. **Refresh the roadmap** in #124 (the maintainer's `/mesa-status`). The release's
   `tag:v1.1.(z+1)` check turns its "Cut …" item Done.

**Pushing to Bioconductor is outward-facing and starts a public build. An agent never does
it without asking.** Ask the human for explicit permission every time, even when an earlier
push was approved, and show the exact command and the commits it will send. By default the
human runs it.

Before handing over the checklist, check that the previous release reached Bioconductor
(`git ls-remote upstream refs/heads/devel` should match the last `v1.1.z` tag), that the
tag exists (`git ls-remote --tags origin`), and that it has a GitHub Release
(`gh release view v1.1.z --repo cruk-mi/mesa`). If any of these is missing, say so first.

## Backports to the release branch

A bug fix for users on the current Bioconductor release goes to `RELEASE_3_24` as `1.0.z`.

1. Land the fix on `main` first, through a normal work PR.
2. Branch off the release branch, and cherry-pick the merged commit:

   ```bash
   git fetch upstream
   git switch -c backport/1.0.(z+1) upstream/RELEASE_3_24
   git cherry-pick -x <commit-on-main>
   ```

3. Add a `# mesa 1.0.(z+1)` entry to `NEWS.md`, and bump `DESCRIPTION` to `1.0.(z+1)`, in
   one commit `chore(version): bump to 1.0.(z+1)`. Run `R CMD check` and `BiocCheck`.
4. **Stop.** The human pushes: `git push upstream backport/1.0.(z+1):RELEASE_3_24`. Ask
   every time, as for `devel`. Never open this branch as a PR against `main`.

## Precedence

The `open-source` plugin's `create-release-checklist` skill describes generic semver
release hygiene. **This skill wins.** mesa's cadence is Bioconductor's, not semver's.

## Related

Open issue [#97](https://github.com/cruk-mi/mesa/issues/97) tracks automating the bump PRs.
If you are working on that issue, this file is the specification.
