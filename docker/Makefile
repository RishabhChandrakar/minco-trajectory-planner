###############################################################################
# minco-trajectory-planner workspace commands: image, build, simulation and real-drone steps.
# Lives in docker/; the workspace root Makefile includes it (run make from the root).
#
#   make docker        build the simulation image (Gazebo + ArduPilot SITL + ROS 2 Humble + MAVROS)   -> minco-sim:humble
#   make docker_real   build the light onboard image for the Raspberry Pi (no Gazebo, no SITL)        -> minco-real:humble
#   make build         colcon build of the planner and the LiDAR driver (again after every git pull / C++ edit)
#   make dev           shell with ROS and the workspace sourced
#
#   EXPERIMENTS are started ONLY by the scripts (they call the internal _steps below):
#       ./swarm_up.sh sim 1  |  ./swarm_up.sh real 1       then   ./swarm_controller.sh    then   ./swarm_commands.sh
#
#   RUNTIME=docker (default) runs every step in a container;  RUNTIME=native runs it on this computer with its own
#   ROS 2 Humble / Gazebo Harmonic / ArduPilot install (ARDUPILOT, ARDUPILOT_GAZEBO point to them). Same scripts, same steps.
###############################################################################

WS        := $(abspath $(dir $(lastword $(MAKEFILE_LIST)))/..)
RUNTIME   ?= docker
ENV       ?= sim
MAV_ID    ?= 1
NS        ?= uav$(MAV_ID)
IMAGE     ?= $(if $(filter real,$(ENV)),minco-real:humble,minco-sim:humble)
TARGET    ?= $(if $(filter real,$(ENV)),real,sim)
# ROS middleware. Zenoh by default (DDS multicast discovery chokes on a Wi-Fi mesh); RMW=rmw_fastrtps_cpp for plain DDS.
RMW       ?= rmw_zenoh_cpp
ROS_DOMAIN_ID ?= 0
RUN_DIR   ?= $(HOME)/.minco
WORLD     ?= $(shell python3 $(WS)/docker/scripts/cfg.py sim world 2>/dev/null || echo obstacle_field)
GUI       ?= $(shell python3 $(WS)/docker/scripts/cfg.py sim gui 2>/dev/null || echo true)
SPEEDUP   ?= $(shell python3 $(WS)/docker/scripts/cfg.py sim speedup 2>/dev/null || echo 1)
FCU_URL   ?= $(shell python3 $(WS)/docker/scripts/cfg.py drone $(MAV_ID) $(ENV) fcu_url 2>/dev/null)
GPU       ?= auto
ARDUPILOT        ?= $(if $(filter native,$(RUNTIME)),$(HOME)/ardupilot,/opt/ardupilot)
ARDUPILOT_GAZEBO ?= $(if $(filter native,$(RUNTIME)),$(HOME)/ardupilot_gazebo,/opt/ardupilot_gazebo)
LOG_DIR   ?= $(WS)/logs/system

ifeq ($(GPU),auto)
  GPU := $(if $(shell docker info 2>/dev/null | grep -i 'runtimes:.*nvidia'),1,0)
endif
TTY := $(shell test -t 0 && echo -t)

# ---- how a step is run ------------------------------------------------------------------------------------------
# $(call RUN,<container name>) <command...>
ENVVARS = RMW_IMPLEMENTATION=$(RMW) ROS_DOMAIN_ID=$(ROS_DOMAIN_ID) MINCO_WS=$(WS) ARDUPILOT=$(ARDUPILOT) \
          ARDUPILOT_GAZEBO=$(ARDUPILOT_GAZEBO) MINCO_SCAN_TOPIC=/$(NS)/scan

DOCKER_RUN = docker run --rm --init -i $(TTY) --network host --ipc host --name $(1) \
	--user $$(id -u):$$(id -g) -e HOME=/home/minco \
	$(foreach v,$(ENVVARS),-e $(v)) -e DISPLAY=$(DISPLAY) -e QT_X11_NO_MITSHM=1 -v /tmp/.X11-unix:/tmp/.X11-unix:rw \
	$(if $(wildcard /dev/dri),--device /dev/dri,) \
	$(if $(filter 1,$(GPU)),--gpus all -e __NV_PRIME_RENDER_OFFLOAD=1 -e __GLX_VENDOR_LIBRARY_NAME=nvidia,) \
	$(if $(filter real,$(ENV)),--privileged -v /run/udev:/run/udev $(foreach d,$(wildcard /dev/ttyUSB* /dev/ttyACM* /dev/ttyAMA* /dev/ttyS0),--device $(d)),) \
	-v $(WS):$(WS) -v $(RUN_DIR):/home/minco/.minco -w $(WS) $(IMAGE)

NATIVE_RUN = env HOME=$(HOME) $(ENVVARS) $(WS)/docker/entrypoint.sh

RUN = $(if $(filter native,$(RUNTIME)),$(NATIVE_RUN),$(call DOCKER_RUN,$(1)))

.PHONY: help docker docker_real build dev shell clean stop doctor lidar_port \
        _router _gazebo _sitl _bridge _mavros _lidar _gate _controller _status _send

help:
	@echo "minco-trajectory-planner ($(WS))"
	@echo ""
	@echo "RUN (only through the scripts, see README)"
	@echo "  ./swarm_up.sh sim 1        Gazebo + SITL + bridge + MAVROS, checks the topics"
	@echo "  ./swarm_up.sh real 1       ON the drone's Pi: Zenoh + MAVROS + LiDAR driver, checks the topics"
	@echo "  ./swarm_controller.sh      the planner node and its status screen"
	@echo "  ./swarm_commands.sh        ARM TAKEOFF GOTO LAND STOP STATUS"
	@echo "  ./swarm_up.sh stop         stop everything"
	@echo ""
	@echo "SET UP"
	@echo "  make docker                simulation image  $(IMAGE)   (PC)"
	@echo "  make docker_real           onboard image minco-real:humble   (Raspberry Pi)"
	@echo "  make build                 colcon build (again after C++ edits or git pull)"
	@echo "  make dev                   shell with the workspace sourced"
	@echo "  make lidar_port            find the LiDAR's serial port (run on the Pi)"
	@echo "  make doctor                one snapshot of the topics of the running stack"
	@echo "  make stop                  stop all minco containers / steps"
	@echo ""
	@echo "Settings: RUNTIME=docker|native  RMW=rmw_zenoh_cpp|rmw_fastrtps_cpp  MAV_ID=1  ROS_DOMAIN_ID=0  GUI=true|false  WORLD=obstacle_field"

# ---- images ----------------------------------------------------------------------------------------------------
docker:
	docker build --target sim -t minco-sim:humble --build-arg USER_UID=$$(id -u) --build-arg USER_GID=$$(id -g) $(WS)

docker_real:
	docker build --target real -t minco-real:humble --build-arg USER_UID=$$(id -u) --build-arg USER_GID=$$(id -g) $(WS)

# ---- build / shell ---------------------------------------------------------------------------------------------
build:
	cd $(WS) && $(call RUN,minco-build) bash -c 'colcon build --base-paths src drivers --cmake-args -DCMAKE_BUILD_TYPE=Release'

dev shell:
	cd $(WS) && $(call RUN,minco-dev) bash

lidar_port:
	python3 $(WS)/docker/scripts/find_lidar.py

stop:
	@$(WS)/docker/scripts/swarm_up.sh stop

doctor:
	cd $(WS) && $(call RUN,minco-doctor) python3 docker/scripts/gate.py --ns $(NS) --once

# ---- internal steps (started by swarm_up.sh / swarm_controller.sh / swarm_commands.sh) ------------------------
_router:
	$(call RUN,minco-router) ros2 run rmw_zenoh_cpp rmw_zenohd

# Gazebo: server (physics + the LiDAR rendering) and, with GUI=true, the window
_gazebo:
	$(call RUN,minco-gazebo) bash -c 'python3 $(WS)/sim/scripts/make_models.py --scan-topic /$(NS)/scan --ardupilot-gazebo $(ARDUPILOT_GAZEBO) \
	  && if [ "$(GUI)" = true ]; then gz sim -s -r -v3 $(WORLD).sdf & sleep 4; gz sim -g -v3; kill %1 2>/dev/null; wait; \
	     else exec gz sim -s -r -v3 --headless-rendering $(WORLD).sdf; fi'

# ArduPilot Copter SITL, connected to the Gazebo plugin (JSON, udp 9002); MAVLink on tcp 5760
_sitl:
	mkdir -p $(RUN_DIR)/sitl/I0
	$(call RUN,minco-sitl) bash -c 'cd $(RUN_DIR)/sitl/I0 2>/dev/null || cd ~/.minco/sitl/I0; exec $(ARDUPILOT)/build/sitl/bin/arducopter --model JSON \
	  --speedup $(SPEEDUP) --slave 0 -I0 --sysid $(MAV_ID) --serial0 tcp:0 --sim-address=127.0.0.1 \
	  --defaults $(ARDUPILOT)/Tools/autotest/default_params/copter.parm,$(ARDUPILOT)/Tools/autotest/default_params/gazebo-iris.parm,$(WS)/sim/ardupilot/minco.parm'

# LiDAR: Gazebo topic -> ROS topic
_bridge:
	$(call RUN,minco-bridge) ros2 run ros_gz_bridge parameter_bridge /$(NS)/scan@sensor_msgs/msg/LaserScan[gz.msgs.LaserScan

# MAVROS + the 10 Hz telemetry stream request the autopilot needs
_mavros:
	@test -n "$(FCU_URL)" || (echo "no fcu_url for drone $(MAV_ID) in config/drones.yaml (or FCU_URL=...)"; exit 1)
	$(call RUN,minco-mavros) bash -c '( sleep 10; ros2 service call /$(NS)/set_stream_rate mavros_msgs/srv/StreamRate "{stream_id: 0, message_rate: 10, on_off: true}" >/dev/null 2>&1 ) & \
	  exec ros2 launch mavros apm.launch fcu_url:=$(FCU_URL) namespace:=$(NS) tgt_system:=$(MAV_ID)'

_lidar:
	$(call RUN,minco-lidar) ros2 launch planner lidar.launch.py namespace:=$(NS) params_file:=$(WS)/config/lidar.yaml

_gate:
	cd $(WS) && mkdir -p $(LOG_DIR) && $(call RUN,minco-gate) python3 docker/scripts/gate.py --ns $(NS) --out $(LOG_DIR)/gate.txt $(if $(filter real,$(ENV)),--real,)

_controller:
	cd $(WS) && $(call RUN,minco-controller) ros2 launch planner mapping_tracking.launch.py namespace:=/$(NS) \
	  params_file:=$(WS)/config/planner/mapping_tracking_params.yaml

_status:
	cd $(WS) && $(call RUN,minco-status) python3 docker/scripts/send_command.py --ns $(NS) --follow

_send:
	@cd $(WS) && $(call RUN,minco-send) python3 docker/scripts/send_command.py --ns $(NS) $(CMD)
