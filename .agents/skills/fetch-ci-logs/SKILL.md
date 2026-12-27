---
name: fetch-ci-logs
description: Find out why a Gitea Actions CI run on gitea.psi.ch is red - list runs and jobs, download a job log without a token, grep it for the real error, and tell a firewall false-red from a regression. Use after a push, when asked "is CI green", or when a job shows failed.
---

# Fetch CI logs

CI is Gitea Actions on https://gitea.psi.ch/mx/Jungfraujoch (`.gitea/workflows/build_and_test.yml`),
started by every push; the Linux jobs run on the server test box, so a push competes with server
tests there. Nothing below needs a login.

`scripts/ci_logs.sh runs [branch] | jobs <run> | log <run> <job> [out]` wraps the three routes.

## Routes

```
R=https://gitea.psi.ch/api/v1/repos/mx/Jungfraujoch
curl -s "$R/commits/<sha>/statuses?limit=50"   # status per job; target_url = /actions/runs/<run>/jobs/<job>
curl -s "$R/actions/runs?limit=5"              # recent runs (API)
curl -s "$R/actions/runs/<run>/jobs"           # jobs of a run: id, name, status, conclusion, steps
# web UI routes - the only ones that serve logs without a token:
curl -s -X POST -H 'Content-Type: application/json' -d '{"logCursors":[]}' \
     https://gitea.psi.ch/mx/Jungfraujoch/actions/runs/<run>        # JSON: state.run.jobs[] (id, name, status)
curl -sL https://gitea.psi.ch/mx/Jungfraujoch/actions/runs/<run>/jobs/<job>/logs -o <job>.log
curl -s "https://gitea.psi.ch/mx/Jungfraujoch/actions?branch=<b>&page=1"   # HTML run list per branch
```

- `<job>` is the global 6-digit job id, not the job's index in the run.
- `<run>` must be the run that owns the job; any other run answers an 11-byte `404 Not Found`.
- The API log route (`$R/actions/jobs/<id>/logs`) returns 401 without a token; use the web route.

## Reading a log

Search for `::error::`, `Failure - `, `exitcode`; for the MSVC viewer job also `error C`,
`error LNK`, `fatal error`, `CMake Error`. The Catch2 suite prints the failing `TEST_CASE` name;
rerun it locally with `tests/jfjoch_test "<name>"`, never the whole suite.

## Firewall false reds

PSI's firewall sometimes rejects a job's own requests back to gitea.psi.ch. No code is involved when:

- `Download the HTML documentation` (Windows/macOS) shows `Unexpected http 403` or
  `Artifact service responded with 403` with a 29127-byte `text/html` body;
- `Configure auth and fetch LFS` shows `batch response: Authorization error`;
- an action clone shows `authorization failed: ... Request Rejected ... support ID is: <n>`.

Check the same step passed in an earlier run on the same code (artifact names and file counts
match), then ask for a re-run (needs a login). If it keeps failing, pass the support ID to PSI
network support. Report "firewall, not code" explicitly, and never claim a job passed that you did
not see pass.
