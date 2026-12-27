#!/bin/bash
# Token-free access to Gitea Actions logs for mx/Jungfraujoch.
#   ci_logs.sh runs [branch] [page]   - run ids, status and commit of recent runs (web UI HTML)
#   ci_logs.sh jobs <run>             - job id, name, status of one run (web UI JSON)
#   ci_logs.sh log  <run> <job> [out] - the job log as text (web UI route; the API one needs a token)
set -e
BASE=${JFJOCH_GITEA_ACTIONS:-https://gitea.psi.ch/mx/Jungfraujoch/actions}
case "${1:-}" in
  runs)
    curl -s "$BASE?branch=${2:-main}&page=${3:-1}" |
      python3 -I -c '
import re,sys
h=sys.stdin.read()
for m in re.finditer(r"action-run-item-(\d+)\" data-status=\"(\w+)\".*?/commit/([0-9a-f]{7,40})", h, re.S):
    print(m.group(1), m.group(2), m.group(3)[:12])' ;;
  jobs)
    curl -s -X POST -H 'Content-Type: application/json' -d '{"logCursors":[]}' "$BASE/runs/${2:?run id}" |
      python3 -I -c '
import json,sys
for j in json.load(sys.stdin)["state"]["run"]["jobs"]:
    print(j["id"], j.get("status"), j.get("duration",""), j["name"])' ;;
  log)
    out=${4:-job_${3:?job id}.log}
    curl -sL "$BASE/runs/${2:?run id}/jobs/$3/logs" -o "$out"
    echo "$out $(wc -c < "$out") bytes"; grep -n -E '::error::|Failure - |exitcode|error C[0-9]|error LNK|fatal error|CMake Error' "$out" | head -40 ;;
  *) sed -n '2,5p' "$0"; exit 2 ;;
esac
