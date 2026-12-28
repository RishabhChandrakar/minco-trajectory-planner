#!/usr/bin/env bash
# The planner node (mapping -> corridor -> MINCO trajectory -> velocity commands) and its status screen.
# Run ./swarm_up.sh first.
#
#   ./swarm_controller.sh [ID]     two panes: the planner (top) and the live status (bottom)
#   ./swarm_controller.sh stop     stop the planner
#
# The planner waits for commands: ./swarm_commands.sh. Its parameters are in config/planner/mapping_tracking_params.yaml
# (edit, restart this script; no rebuild). NO_ATTACH=1 creates the session only.
set -uo pipefail
SELF="$(readlink -f "$0")"
REPO="$(cd "$(dirname "$SELF")/../.." && pwd)"
SESSION="${MINCO_CTL_SESSION:-minco-ctl}"
RUNTIME="${RUNTIME:-docker}"; RMW="${RMW:-rmw_zenoh_cpp}"
STATE_DIR="$REPO/logs/system/.state"
die() { printf '\033[1;91mswarm_controller: %s\033[0m\n' "$*" >&2; exit 1; }

if [ "${1:-}" = stop ]; then
  tmux send-keys -t "=$SESSION" C-c 2>/dev/null || true; sleep 1
  for n in controller status; do
    f="$STATE_DIR/$n.pid"; [ -e "$f" ] || continue
    pid="$(cat "$f")"; kill -INT -- "-$pid" 2>/dev/null || kill -INT "$pid" 2>/dev/null
    for _ in $(seq 1 20); do kill -0 "$pid" 2>/dev/null || break; sleep 0.25; done
    kill -0 "$pid" 2>/dev/null && kill -TERM -- "-$pid" 2>/dev/null; rm -f "$f"
  done
  command -v docker >/dev/null && docker stop -t 5 minco-controller minco-status >/dev/null 2>&1
  tmux kill-session -t "=$SESSION" 2>/dev/null; echo "controller stopped"; exit 0
fi

ID="${1:-1}"; ENVNAME="${ENV:-}"
if [ -z "$ENVNAME" ]; then ENVNAME=sim; [ -f "$REPO/logs/system/latest/lidar.log" ] && ENVNAME=real; fi
[ -f "$REPO/logs/system/gate.txt" ] || die "the stack is not up: run ./swarm_up.sh sim|real $ID first"
grep -q '^ALL_OK=1' "$REPO/logs/system/gate.txt" || echo "warning: the topics are not all flowing yet (see ./swarm_up.sh)"
tmux has-session -t "=$SESSION" 2>/dev/null && die "already running: tmux attach -t $SESSION  (./swarm_controller.sh stop)"

LOGDIR="$(readlink -f "$REPO/logs/system/latest")"; mkdir -p "$LOGDIR" "$STATE_DIR"
STEP="$REPO/docker/scripts/step.sh"
tmux new-session -d -s "$SESSION" -x 200 -y 50 -n ctl
tmux set-option -t "=$SESSION" mouse on >/dev/null 2>&1
tmux send-keys -t "=$SESSION:ctl" -l "$STEP controller _controller $LOGDIR $STATE_DIR $ENVNAME $ID $RUNTIME $RMW"; tmux send-keys -t "=$SESSION:ctl" Enter
tmux split-window -t "=$SESSION:ctl" -v -l 12 -d
tmux send-keys -t "=$SESSION:ctl.1" -l "$STEP status _status $LOGDIR $STATE_DIR $ENVNAME $ID $RUNTIME $RMW"; tmux send-keys -t "=$SESSION:ctl.1" Enter

echo "planner started (top: planner log, bottom: live status).  Next: ./swarm_commands.sh"
if [ -z "${NO_ATTACH:-}" ] && [ -t 1 ]; then exec tmux attach -t "=$SESSION"; fi
