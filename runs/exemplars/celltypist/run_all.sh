#!/bin/bash
# Runs the three CellTypist exemplar plans over stdio against the delivered server.
X=/home/asu/Science/paper2agent-runs/exemplars; C=/home/asu/Science/paper2agent-runs/exemplars/celltypist; PY=$X/servers/celltypist-mcp/.venv/bin/python; SRV=$X/servers/celltypist-mcp/src/celltypist_mcp.py
export MCP_ENV_CELLTYPIST_FOLDER=$C/celltypist_home
( for d in zenodo19581815 zenodo20988712; do /usr/bin/time -v $PY $X/scripts/mcp_call.py $SRV $PY $C/$d/plan.json $C/$d/results.json > $C/$d/mcp_log.txt 2>&1; echo "$d exit $?"; done ) &
( /usr/bin/time -v $PY $X/scripts/mcp_call.py $SRV $PY $C/GSE206289/plan.json $C/GSE206289/results.json > $C/GSE206289/mcp_log.txt 2>&1; echo "GSE206289 exit $?" ) &
wait
