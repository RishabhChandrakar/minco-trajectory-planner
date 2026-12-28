#!/usr/bin/env bash
# Starts the infrastructure of one use case in a tmux session, one pane per step, and checks that the topics flow.
#
#   ./swarm_up.sh sim  [ID]     simulation (PC):  Zenoh router, Gazebo, ArduPilot SITL, LiDAR bridge, MAVROS
#   ./swarm_up.sh real [ID]     real drone (run it ON the drone's Raspberry Pi):  Zenoh router, MAVROS, LiDAR driver
#   ./swarm_up.sh stop          stop everything that this script started (also the controller and command panes)
#
#   ID = the drone number (default 1): ROS namespace /uav<ID>, MAVLink system id <ID>, entry <ID> of config/drones.yaml.
#
# A step starts only after the topics of the previous one flow. Next: ./swarm_controller.sh, then ./swarm_commands.sh.
# Settings (environment):  RUNTIME=docker|native  RMW=rmw_zenoh_cpp|rmw_fastrtps_cpp  GUI=true|false  ROS_DOMAIN_ID=0
#                          GATE_TIMEOUT=180  NO_ATTACH=1 (create the session, do not attach)  ENV_FILE
# Output of every step: logs/system/<time>/<step>.log
set -uo pipefail

SELF="$(readlink -f "$0")"
REPO="$(cd "$(dirname "$SELF")/../.." && pwd)"
SESSION="${MINCO_SESSION:-minco}"
CTL_SESSION="${MINCO_CTL_SESSION:-minco-ctl}"
CMD_SESSION="${MINCO_CMD_SESSION:-minco-cmd}"
RUNTIME="${RUNTIME:-docker}"
RMW="${RMW:-rmw_zenoh_cpp}"
GATE_TIMEOUT="${GATE_TIMEOUT:-180}"
STATE_DIR="$REPO/logs/system/.state"
export RUNTIME RMW

die()  { printf '\033[1;91mswarm_up: %s\033[0m\n' "$*" >&2; exit 1; }
info() { printf '\033[96m%s\033[0m\n' "$*"; }
ok()   { printf '\033[92m  ok  %s\033[0m\n' "$*"; }

MODE="${1:-}"; ID="${2:-1}"
case "$MODE" in sim|gazebo) ENVNAME=sim ;; real) ENVNAME=real ;; stop) ;; *) sed -n '2,13p' "$SELF" | sed 's/^# \{0,1\}//'; exit 1 ;; esac
export MAV_ID="$ID" ENV="${ENVNAME:-sim}"
NS="uav$ID"

# ---------------------------------------------------------------- stop
kill_step() {   # pid file of a native step: its process group first (INT = clean ROS shutdown), then TERM, KILL
  local f="$1" pid
  pid="$(cat "$f" 2>/dev/null)" || return 0
  [ -n "$pid" ] && kill -0 "$pid" 2>/dev/null || { rm -f "$f"; return 0; }
  kill -INT -- "-$pid" 2>/dev/null || kill -INT "$pid" 2>/dev/null
  for _ in $(seq 1 40); do kill -0 "$pid" 2>/dev/null || break; sleep 0.25; done
  kill -0 "$pid" 2>/dev/null && { kill -TERM -- "-$pid" 2>/dev/null || kill -TERM "$pid" 2>/dev/null; sleep 1; }
  kill -0 "$pid" 2>/dev/null && { kill -KILL -- "-$pid" 2>/dev/null || kill -KILL "$pid" 2>/dev/null; }
  rm -f "$f"
}

stop_all() {
  local s c
  for s in "$CMD_SESSION" "$CTL_SESSION" "$SESSION"; do
    tmux has-session -t "=$s" 2>/dev/null || continue
    tmux send-keys -t "=$s" C-c 2>/dev/null || true       # Ctrl-C in the panes: clean shutdown of ROS
  done
  sleep 1
  # docker: only our own containers (minco-*)
  if command -v docker >/dev/null 2>&1; then
    for c in $(docker ps --format '{{.Names}}' 2>/dev/null | grep '^minco-' || true); do
      echo "stopping $c"; docker stop -t 5 "$c" >/dev/null 2>&1 || true
    done
  fi
  # native: the process groups recorded by step.sh
  if [ -d "$STATE_DIR" ]; then
    for f in "$STATE_DIR"/*.pid; do [ -e "$f" ] || continue; echo "stopping $(basename "$f" .pid)"; kill_step "$f"; done
  fi
  for s in "$CMD_SESSION" "$CTL_SESSION" "$SESSION"; do tmux kill-session -t "=$s" 2>/dev/null || true; done
  echo "stopped"
}

[ "$MODE" = stop ] && { stop_all; exit 0; }

# ---------------------------------------------------------------- helpers
command -v tmux >/dev/null || die "tmux is needed:  sudo apt-get install tmux"
if [ "$RUNTIME" = docker ]; then
  command -v docker >/dev/null || die "docker is needed (or RUNTIME=native)"
  IMG="minco-$ENV:humble"
  docker image inspect "$IMG" >/dev/null 2>&1 || die "image $IMG is missing: run  make docker$([ "$ENV" = real ] && echo _real)"
fi
[ -f "$REPO/install/setup.bash" ] || die "the workspace is not built: run  make build$([ "$RUNTIME" = native ] && echo ' RUNTIME=native')"
if tmux has-session -t "=$SESSION" 2>/dev/null; then die "already running (tmux session '$SESSION'). ./swarm_up.sh stop first"; fi

STAMP="$(date +%Y%m%d_%H%M%S)"
LOGDIR="$REPO/logs/system/${ENV}_$STAMP"; mkdir -p "$LOGDIR" "$STATE_DIR"
ln -sfn "$LOGDIR" "$REPO/logs/system/latest"
GATE_FILE="$REPO/logs/system/gate.txt"; rm -f "$GATE_FILE"

wait_tcp() {   # host port seconds
  local t=$(( $(date +%s) + $3 ))
  while [ "$(date +%s)" -lt "$t" ]; do (exec 3<>"/dev/tcp/$1/$2") 2>/dev/null && return 0; sleep 0.5; done; return 1
}
wait_gate() {  # key seconds
  local t=$(( $(date +%s) + $2 ))
  while [ "$(date +%s)" -lt "$t" ]; do grep -q "^$1=1" "$GATE_FILE" 2>/dev/null && return 0; sleep 1; done; return 1
}

# each step: its own tmux pane. The pane runs step.sh, which records the process group (for `stop`) and logs the output.
PANES=0
start_step() {   # step-name make-target
  local name="$1" target="$2" extra="${3:-}"
  local pane
  if [ "$PANES" -eq 0 ]; then
    tmux new-session -d -s "$SESSION" -x 220 -y 60 -n up
    tmux set-option -t "=$SESSION" mouse on >/dev/null 2>&1
    pane="$(tmux list-panes -t "=$SESSION:up" -F '#{pane_id}' | head -1)"
  else
    pane="$(tmux split-window -t "=$SESSION:up" -d -P -F '#{pane_id}')"
    tmux select-layout -t "=$SESSION:up" tiled >/dev/null
  fi
  tmux select-pane -t "$pane" -T "$name" 2>/dev/null || true
  tmux send-keys -t "$pane" -l "$REPO/docker/scripts/step.sh $name $target $LOGDIR $STATE_DIR $ENV $MAV_ID $RUNTIME $RMW $extra"
  tmux send-keys -t "$pane" Enter
  PANES=$((PANES+1))
}
fail() { printf '\033[1;91m  FAILED %s\033[0m\n' "$*" >&2; echo "  logs: $LOGDIR" >&2; echo "  the panes are still open:  tmux attach -t $SESSION   (./swarm_up.sh stop to clean up)" >&2; exit 1; }

# ---------------------------------------------------------------- start
info "== $MODE, drone $ID ($NS), runtime $RUNTIME, middleware $RMW =="

if [ "$RMW" = rmw_zenoh_cpp ]; then
  info "1. Zenoh router";   start_step router _router
  wait_tcp 127.0.0.1 7447 40 || fail "the Zenoh router does not listen on tcp 7447"; ok "router up"
fi
start_step gate _gate

if [ "$ENV" = sim ]; then
  info "2. Gazebo + ArduPilot SITL"
  start_step gazebo _gazebo "GUI=${GUI:-$(python3 "$REPO/docker/scripts/cfg.py" sim gui 2>/dev/null || echo true)}"
  sleep 8
  start_step sitl _sitl
  wait_tcp 127.0.0.1 5760 90 || fail "SITL does not listen on tcp 5760 (see $LOGDIR/sitl.log)"; ok "SITL MAVLink port open"
  info "3. LiDAR bridge (Gazebo -> /$NS/scan)"
  start_step bridge _bridge
  wait_gate scan "$GATE_TIMEOUT" || fail "no /$NS/scan (Gazebo lidar or bridge; see $LOGDIR/gazebo.log, bridge.log)"; ok "/$NS/scan flows"
  info "4. MAVROS"
  start_step mavros _mavros
else
  info "2. MAVROS on the flight controller"
  start_step mavros _mavros
  wait_gate mavros_connected "$GATE_TIMEOUT" || fail "MAVROS does not connect to the flight controller (see $LOGDIR/mavros.log; check fcu_url in config/drones.yaml)"; ok "flight controller connected"
  info "3. LiDAR driver"
  start_step lidar _lidar
fi
wait_gate mavros_connected "$GATE_TIMEOUT" || fail "MAVROS is not connected to the autopilot"; ok "MAVROS connected"
wait_gate pose "$GATE_TIMEOUT"     || fail "no /$NS/local_position/pose (the autopilot has no position yet; SITL needs ~30 s for the EKF)"; ok "position flows"
wait_gate velocity "$GATE_TIMEOUT" || fail "no /$NS/local_position/velocity_local"; ok "velocity flows"
wait_gate scan "$GATE_TIMEOUT"     || fail "no /$NS/scan"; ok "LiDAR scan flows"

printf '\n\033[1;92mREADY: state, position, velocity and LiDAR scan of /%s are flowing.\033[0m\n' "$NS"
echo "  next:  ./swarm_controller.sh      then      ./swarm_commands.sh"
echo "  look:  tmux attach -t $SESSION    (Ctrl-b d leaves)   logs: $LOGDIR"
if [ -z "${NO_ATTACH:-}" ] && [ -t 1 ]; then exec tmux attach -t "=$SESSION"; fi
