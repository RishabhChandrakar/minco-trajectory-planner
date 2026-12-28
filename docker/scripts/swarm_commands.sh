#!/usr/bin/env bash
# The commands for the running planner. Run ./swarm_up.sh and ./swarm_controller.sh first.
#
#   ./swarm_commands.sh [ID]                 a tmux window with one pane per command: click a pane, type its values, Enter
#   ./swarm_commands.sh send "GOTO 12 0 1.5"  send one command from the shell (scripts, tests)         [ID with MAV_ID=2]
#   ./swarm_commands.sh stop                 close the command panes (everything else keeps running)
#
#   ARM                 GUIDED mode + arm the motors
#   TAKEOFF [alt]       arm if needed, climb to alt (default 1.5 m), then hover
#   GOTO x y z          fly to the point (ENU metres, origin = where the drone armed; z = height), around obstacles
#   STOP                cancel the flight to the goal, hover where it is
#   LAND                land where it is
#   STATUS              what the planner is doing (the bottom pane of ./swarm_controller.sh shows it live)
set -uo pipefail
SELF="$(readlink -f "$0")"
REPO="$(cd "$(dirname "$SELF")/../.." && pwd)"
SESSION="${MINCO_CMD_SESSION:-minco-cmd}"
RUNTIME="${RUNTIME:-docker}"; RMW="${RMW:-rmw_zenoh_cpp}"
export RUNTIME RMW
die() { printf '\033[1;91mswarm_commands: %s\033[0m\n' "$*" >&2; exit 1; }

case "${1:-}" in
  stop) tmux kill-session -t "=$SESSION" 2>/dev/null; echo "command panes closed"; exit 0 ;;
  send) shift; ID="${MAV_ID:-1}"
        exec make -s --no-print-directory -C "$REPO" _send ENV="${ENV:-sim}" MAV_ID="$ID" RUNTIME="$RUNTIME" RMW="$RMW" CMD="$*" ;;
esac

ID="${1:-1}"
tmux has-session -t "=$SESSION" 2>/dev/null && die "already open: tmux attach -t $SESSION  (./swarm_commands.sh stop)"
tmux new-session -d -s "$SESSION" -x 200 -y 50 -n cmd
tmux set-option -t "=$SESSION" mouse on >/dev/null 2>&1
first=1
for c in ARM TAKEOFF GOTO STOP LAND STATUS; do
  if [ "$first" = 1 ]; then pane="$(tmux list-panes -t "=$SESSION:cmd" -F '#{pane_id}' | head -1)"
  else pane="$(tmux split-window -t "=$SESSION:cmd" -d -P -F '#{pane_id}')"; tmux select-layout -t "=$SESSION:cmd" tiled >/dev/null; fi
  tmux send-keys -t "$pane" -l "RUNTIME=$RUNTIME RMW=$RMW ENV=${ENV:-sim} $REPO/docker/scripts/cmd_pane.sh $c $ID"; tmux send-keys -t "$pane" Enter
  first=0
done
if [ -z "${NO_ATTACH:-}" ] && [ -t 1 ]; then exec tmux attach -t "=$SESSION"; fi
echo "command panes: tmux attach -t $SESSION"
