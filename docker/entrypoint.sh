#!/bin/bash
# Source ROS 2 and the workspace (the repository, after `make build`), set the Gazebo paths, then run the command.
# Used as the container ENTRYPOINT and, with RUNTIME=native, directly on the host.
set -e
source /opt/ros/humble/setup.bash
if [ -n "${MINCO_WS}" ] && [ -f "${MINCO_WS}/install/setup.bash" ]; then
  source "${MINCO_WS}/install/setup.bash"
fi
AG="${ARDUPILOT_GAZEBO:-/opt/ardupilot_gazebo}"
if [ -d "$AG" ]; then
  export GZ_SIM_SYSTEM_PLUGIN_PATH="$AG/build${GZ_SIM_SYSTEM_PLUGIN_PATH:+:$GZ_SIM_SYSTEM_PLUGIN_PATH}"
  export GZ_SIM_RESOURCE_PATH="${HOME}/.minco/models:${MINCO_WS:-/nonexistent}/sim/worlds:$AG/models:$AG/worlds${GZ_SIM_RESOURCE_PATH:+:$GZ_SIM_RESOURCE_PATH}"
fi
exec "$@"
