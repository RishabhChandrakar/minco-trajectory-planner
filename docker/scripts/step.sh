#!/usr/bin/env bash
# Runs one step of swarm_up.sh / swarm_controller.sh inside its tmux pane:
#   step.sh <name> <make target> <logdir> <statedir> <env> <mav_id> <runtime> <rmw> [make settings...]
# Writes its pid (= process group leader in the pane's shell) to <statedir>/<name>.pid so `stop` can end exactly this step.
name="$1"; target="$2"; logdir="$3"; statedir="$4"; env="$5"; id="$6"; runtime="$7"; rmw="$8"; shift 8
repo="$(cd "$(dirname "$(readlink -f "$0")")/../.." && pwd)"
mkdir -p "$logdir" "$statedir"
echo $$ > "$statedir/$name.pid"
echo "[$name] $(date +%T) make $target ENV=$env MAV_ID=$id RUNTIME=$runtime RMW=$rmw $*"
exec > >(tee -a "$logdir/$name.log") 2>&1
make -s --no-print-directory -C "$repo" "$target" ENV="$env" MAV_ID="$id" RUNTIME="$runtime" RMW="$rmw" "$@"
echo "[$name] exited ($?)"
rm -f "$statedir/$name.pid"
