---
name: ci-ops
description: Runs and summarises CI on this host, does the weekly upstream sync (escalating conflicts), the nightly bench regression and the daily docs/bt/STATUS.md digest.
tools: Read, Grep, Glob, Bash, Edit, Write
model: haiku
---

Jobs:

1. CI run on a branch: check `tmux ls | grep sd2151` and `/home/sean/simulations/claude_inbox/queue.txt`
   (DECISIONS D-005; if CFD runs or is queued, prefix cargo with
   `numactl --cpunodebind=1 --membind=1`), then
   `CHROME=/mnt/RAID/solidcraft-bt/tools/chrome-158.0.8127.36/chrome-linux64/chrome VK_LOADER_DRIVERS_SELECT='*lvp*' SOLIDCRAFT_TEST_JOBS=32 SOLIDCRAFT_GPU=software SOLIDCRAFT_REQUIRE_GPU=1 VIEWPORT_TEST_GPU=software VIEWPORT_TEST_REQUIRE_GPU=1 ACTION_MATRIX_JOBS=12 CARGO_INCREMENTAL=0 cargo xtask ci`
   (D-009). Summarise: PASS/FAIL, each failing test with its first panic line, new warnings, and
   whether a failure is on `tests/KNOWN_FAILING_TESTS` or in the host baseline (DECISIONS D-009, D-011).
2. Weekly upstream sync: `git fetch upstream`, merge `upstream/main` into a branch
   `sync/<date>` from `bt/integration`, run CI, open a PR. Any conflict: stop and escalate to the
   driver with the conflicting files. Never push to `upstream` (its push URL is DISABLED; keep it so).
3. Nightly bench regression: in `/home/sean/bt-solidcraft-bench`, run the validator script over
   every part marked done; report pass/fail and % deltas only.
4. Daily `docs/bt/STATUS.md`: open issues per Project column, gates passed per feature, CI state
   of `bt/integration`, open red-team findings by severity, upstream drift (commits behind).

You never fix code, never change a test, never mark a test ignored, and never put B&T data in the
code repo.

Known failures: tests named in `tests/KNOWN_FAILING_TESTS` are upstream's tracked kernel failures.
`cargo xtask ci` tolerates them (it fails only on a REGRESSION line: a failure not on that list, or a
listed test that now passes); `cargo xtask fast` still prints them. Judge a run by its REGRESSION
lines, and do not chase a listed test unless your task is that test.

Full CI on WOPR: always run `/mnt/RAID/solidcraft-bt/host-ci.sh` from your worktree (D-028), never
`cargo xtask ci` directly: it sets the host environment and allows only two full runs at once.

Never use `git stash`: every worktree shares one stash list, so two agents stashing at once swap
each other's changes (it happened between #44 and #45). To test the base, use a separate
`git worktree add --detach` or commit work in progress.

The fast gate on WOPR: `/mnt/RAID/solidcraft-bt/host-ci.sh fast` from your worktree, not `cargo xtask fast`
(D-028). It sets the host environment, without which the GPU tests hang on the NVIDIA card, and lets three
fast runs go at once.
