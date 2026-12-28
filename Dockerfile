# minco-trajectory-planner: ROS 2 Humble + MAVROS + Zenoh (+ Gazebo Harmonic and ArduPilot SITL for the simulation).
#
#   make docker        simulation image  (target sim,  PC, amd64)      -> minco-sim:humble
#   make docker_real   onboard image     (target real, Raspberry Pi)   -> minco-real:humble   (no Gazebo, no SITL)
#
# The workspace (this repository) is NOT copied in: the Makefile mounts it and `make build` runs colcon in it.
# Base image is multi-arch: the same Dockerfile builds on a PC (amd64) and on a Raspberry Pi 5 (arm64).
FROM docker.io/ros:humble AS base

ENV DEBIAN_FRONTEND=noninteractive \
    ROS_DISTRO=humble

RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential cmake git wget curl ca-certificates sudo tmux nano less \
        python3-pip python3-colcon-common-extensions python3-serial python3-numpy python3-yaml \
        libeigen3-dev netcat-openbsd iproute2 psmisc \
        ros-humble-mavros ros-humble-mavros-extras \
        ros-humble-rmw-zenoh-cpp \
        ros-humble-tf2-ros \
    && rm -rf /var/lib/apt/lists/*

# MAVROS needs the GeographicLib datasets (geoid), downloaded once
RUN wget -q https://raw.githubusercontent.com/mavlink/mavros/ros2/mavros/scripts/install_geographiclib_datasets.sh \
    && bash ./install_geographiclib_datasets.sh && rm -f install_geographiclib_datasets.sh

# Non-root user matching the host user, so files written into the mounted workspace keep the right owner
ARG USERNAME=minco
ARG USER_UID=1000
ARG USER_GID=1000
RUN (getent group ${USER_GID} || groupadd --gid ${USER_GID} ${USERNAME}) \
    && useradd --uid ${USER_UID} --gid ${USER_GID} -m -s /bin/bash ${USERNAME} \
    && usermod -aG dialout ${USERNAME} \
    && echo "${USERNAME} ALL=(ALL) NOPASSWD:ALL" > /etc/sudoers.d/${USERNAME} && chmod 0440 /etc/sudoers.d/${USERNAME}

# Zenoh is the default ROS middleware (DDS multicast discovery chokes on a Wi-Fi mesh). `make ... RMW=rmw_fastrtps_cpp` switches back.
ENV RMW_IMPLEMENTATION=rmw_zenoh_cpp

COPY docker/entrypoint.sh /entrypoint.sh
RUN chmod +x /entrypoint.sh
ENTRYPOINT ["/entrypoint.sh"]
CMD ["bash"]


# ---- onboard (Raspberry Pi): the base is enough ---------------------------------------------------
FROM base AS real


# ---- simulation: Gazebo Harmonic + ardupilot_gazebo plugin + ArduPilot Copter SITL + ros_gz bridge ---
FROM base AS sim

RUN curl -fsSL https://packages.osrfoundation.org/gazebo.gpg -o /usr/share/keyrings/pkgs-osrf-archive-keyring.gpg \
    && echo "deb [arch=$(dpkg --print-architecture) signed-by=/usr/share/keyrings/pkgs-osrf-archive-keyring.gpg] https://packages.osrfoundation.org/gazebo/ubuntu-stable jammy main" \
        > /etc/apt/sources.list.d/gazebo-stable.list \
    && apt-get update && apt-get install -y --no-install-recommends \
        gz-harmonic libgz-sim8-dev rapidjson-dev libopencv-dev \
        libgstreamer1.0-dev libgstreamer-plugins-base1.0-dev gstreamer1.0-plugins-bad gstreamer1.0-libav gstreamer1.0-gl \
        ros-humble-ros-gzharmonic-bridge \
        mesa-utils libgl1-mesa-dri libegl1 libx11-xcb1 libxkbcommon-x11-0 qtwayland5 \
        gawk ccache \
    && rm -rf /var/lib/apt/lists/*

# ardupilot_gazebo: the Gazebo plugin that talks to SITL (pinned commit)
ARG ARDUPILOT_GAZEBO_REF=65937b7
RUN git clone https://github.com/ArduPilot/ardupilot_gazebo /opt/ardupilot_gazebo \
    && cd /opt/ardupilot_gazebo && git checkout ${ARDUPILOT_GAZEBO_REF} \
    && cmake -S . -B build -DCMAKE_BUILD_TYPE=RelWithDebInfo && cmake --build build -j"$(nproc)"

# ArduPilot Copter SITL (pinned tag), built once from source
ARG ARDUPILOT_REF=Copter-4.5.7
RUN pip3 install --no-cache-dir "empy==3.3.4" pexpect future pymavlink \
    && git clone --depth 1 --branch ${ARDUPILOT_REF} --recurse-submodules --shallow-submodules https://github.com/ArduPilot/ardupilot /opt/ardupilot \
    && cd /opt/ardupilot && ./waf configure --board sitl && ./waf copter -j"$(nproc)" \
    && rm -rf /opt/ardupilot/.git /opt/ardupilot/modules/*/.git

ENV ARDUPILOT=/opt/ardupilot \
    ARDUPILOT_GAZEBO=/opt/ardupilot_gazebo \
    GZ_SIM_SYSTEM_PLUGIN_PATH=/opt/ardupilot_gazebo/build \
    NVIDIA_VISIBLE_DEVICES=all \
    NVIDIA_DRIVER_CAPABILITIES=all
