#!/usr/bin/env bash
# One pane of swarm_commands.sh: asks for the values of one command, sends it, asks again.   cmd_pane.sh <COMMAND> <MAV_ID>
cd "$(dirname "$(readlink -f "$0")")/../.."
CMD="$1"; export MAV_ID="${2:-1}"
send() { make -s --no-print-directory _send CMD="$1" 2>&1 | grep -v '^make' || true; }
while true; do
  clear
  case "$CMD" in
    ARM)      echo "ARM: GUIDED mode + arm the motors"; read -r -p "press Enter to send > " _; send "ARM" ;;
    TAKEOFF)  echo "TAKEOFF: arms if needed, climbs, then hovers"; read -r -p "altitude in m [1.5] > " v; send "TAKEOFF ${v:-1.5}" ;;
    GOTO)     echo "GOTO: fly to x y z (ENU metres, origin = where it armed; z = height)"; read -r -p "x y z [16 0 1.5] > " v; send "GOTO ${v:-16 0 1.5}" ;;
    LAND)     echo "LAND: land where it is"; read -r -p "press Enter to send > " _; send "LAND" ;;
    STOP)     echo "STOP: cancel the flight to the goal and hover"; read -r -p "press Enter to send > " _; send "STOP" ;;
    STATUS)   echo "STATUS"; read -r -p "press Enter to read > " _; send "STATUS" ;;
  esac
  read -r -p "[Enter = again] " _
done
