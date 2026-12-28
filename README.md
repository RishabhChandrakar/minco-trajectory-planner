# minco-trajectory-planner
**Minco trajectory** planner is designed to generate smooth, dynamically feasible, and time-efficient trajectories for quadrotors in complex environments. It uses polynomial optimization to ensure continuity and low control effort while satisfying system constraints. The formulation is lightweight and efficient, making it suitable for real-time use even on low-cost, resource-constrained onboard computers. It also integrates well with control and planning modules for agile autonomous flight.



<p align="center">
  <!-- <img src="media_files/minco_trajectory_planner_hardware_1-ezgif.com-video-to-gif-converter.gif" width = "800" height = "225"/> -->
  <img src="media_files/obstacle_avoidance_simulation_1.gif" width = "400" height = "225"/>
  <img src="media_files/minco_trajectory_planner.jpeg" width = "400" height = "225"/>
  <!-- <img src="files/icra20_1.gif" width = "320" height = "180"/> -->
</p>

<!-- Complete videos: 
[video1](https://www.youtube.com/watch?v=NvR8Lq2pmPg&feature=emb_logo),
[video2](https://www.youtube.com/watch?v=YcEaFTjs-a0), 
[video3](https://www.youtube.com/watch?v=toGhoGYyoAY). 
Demonstrations about this work have been reported on the IEEE Spectrum: [page1](https://spectrum.ieee.org/automaton/robotics/robotics-hardware/video-friday-nasa-lemur-robot), [page2](https://spectrum.ieee.org/automaton/robotics/robotics-hardware/video-friday-india-space-humanoid-robot),
[page3](https://spectrum.ieee.org/automaton/robotics/robotics-hardware/video-friday-soft-exoskeleton-glove-extra-thumb) (search for _HKUST_ in the pages).

-->

To run this project in minutes, check [Quick Start](#1-Quick-Start). Check other sections for more detailed information.

Please kindly star :star: this project if it helps you. We take great efforts to develope and maintain it :grin::grin:.






## Table of Contents

* [Quick Start](#1-Quick-Start)
* [Algorithms and Papers](#2-Algorithms-and-Papers)       <!-- * [Run Simulations](#4-run-simulations) -->
* [Repository Structure](#3-repository-structure)
* [Use in Your Application](#4-use-in-your-application)
* [Parameters](#5-Parameters)
<!-- * [Known issues](#known-issues) -->


## 1. Quick Start

Tested on Ubuntu 22.04 (ROS 2 Humble). Everything runs in Docker (ROS 2, MAVROS, Gazebo Harmonic, ArduPilot SITL); only Docker and tmux are needed on the PC.

```
sudo apt-get install tmux
git clone git@github.com:RishabhChandrakar/minco-trajectory-planner.git
cd minco-trajectory-planner
make docker && make build        # the image (several GB, once), then the planner and the LiDAR driver
```

**Simulation** (a drone with a 2D LiDAR in an obstacle field, ArduPilot SITL, MAVROS):

```
./swarm_up.sh sim 1              # Gazebo + SITL + LiDAR bridge + MAVROS, then checks the topics are flowing
./swarm_controller.sh            # the planner (top pane) and its live status (bottom pane)
./swarm_commands.sh              # one pane per command: ARM  TAKEOFF  GOTO  STOP  LAND  STATUS
./swarm_up.sh stop               # stop everything
```
In the `TAKEOFF` pane press Enter (1.5 m), wait until the status says `HOVER`, then in the `GOTO` pane type `16 0 1.5`.
From a script: `./swarm_commands.sh send "GOTO 16 0 1.5"`.

**Real drone** (Matek H743 flight controller + Raspberry Pi 5 + STL-27L LiDAR). Log in to the drone's Pi with `ssh` and run there, in the repository:

```
make docker_real && make build   # once, on the Pi (arm64 image, no Gazebo)
python3 docker/scripts/find_lidar.py   # which serial port is the LiDAR? put it in config/lidar.yaml
./swarm_up.sh real 1             # Zenoh router + MAVROS (flight controller) + LiDAR driver, checks the topics
./swarm_controller.sh
./swarm_commands.sh
```

Without Docker, using the ROS 2 / Gazebo / ArduPilot installed on the computer: add `RUNTIME=native` to every command
(`make build RUNTIME=native`, `RUNTIME=native ./swarm_up.sh sim 1`, ...; `ARDUPILOT` and `ARDUPILOT_GAZEBO` default to `~/ardupilot` and `~/ardupilot_gazebo`).
Plain DDS instead of Zenoh: `RMW=rmw_fastrtps_cpp`.

<!-- You will find the random map and the drone in ```Rviz```. You can select goals for the drone to reach using the ```2D Nav Goal``` tool. A sample simulation is showed [here](#demo1). -->


## 2. Algorithms and Papers

<!-- The project contains a collection of robust and computationally efficient algorithms for quadrotor fast flight:
* Kinodynamic path searching
* B-spline-based trajectory optimization
* Topological path searching and path-guided optimization
* Perception-aware planning strategy (to appear)

These methods are detailed in our papers listed below. 

Please cite at least one of our papers if you use this project in your research: [Bibtex](files/bib.txt).

- [__Robust and Efficient Quadrotor Trajectory Generation for Fast Autonomous Flight__](https://ieeexplore.ieee.org/document/8758904), Boyu Zhou, Fei Gao, Luqi Wang, Chuhao Liu and Shaojie Shen, IEEE Robotics and Automation Letters (**RA-L**), 2019.
- [__Robust Real-time UAV Replanning Using Guided Gradient-based Optimization and Topological Paths__](https://arxiv.org/abs/1912.12644), Boyu Zhou, Fei Gao, Jie Pan and Shaojie Shen, IEEE International Conference on Robotics and Automation (__ICRA__), 2020.
- [__RAPTOR: Robust and Perception-aware Trajectory Replanning for Quadrotor Fast Flight__](https://arxiv.org/abs/2007.03465), Boyu Zhou, Jie Pan, Fei Gao and Shaojie Shen, IEEE Transactions on Robotics (__T-RO__). 

-->

All planning algorithms along with other key modules, such as mapping, sfc generation are implemented in __minco-trajectory-planner__:

- __mapping__: The online mapping algorithms. The map is built using 2D LiDAR data from the `/scan` topic along with odometry. It takes in raw scan data of 2-D Lidar  and lidar pose (odometry) pairs as input, do raycasting to update a probabilistic volumetric map, and build an occupancy grid map for the planning system. We maintain a local occupancy grid centered around the drone, where each cell stores the belief of being occupied. 

<p align="center">
  <!-- <img src="media_files/minco_trajectory_planner_hardware_1-ezgif.com-video-to-gif-converter.gif" width = "800" height = "225"/> -->
  <img src="media_files/mapping_alone_2.png" width = "800" height = "600"/>
  <!-- <img src="media_files/minco_trajectory_planner.jpeg" width = "400" height = "225"/> -->
  <!-- <img src="files/icra20_1.gif" width = "320" height = "180"/> -->
</p>

- __sfc_generation__: This module consists of  a Safe Flight Corridor (SFC) generation pipeline that converts obstacle-rich space into convex polytopes, using seed voxel extraction, rectangle expansion, QuickHull Algorithms . A dedicated C++ CorridorBuilder module then assembles and merges these polytopes along the A-star generated path to form a continuous safe corridor for trajectory optimization.

<p align="center">
  <img src="media_files/sfc_1_zoomed.png" width = "800" height = "600"/> 
  <!-- <img src="files/icra20_1.gif" width = "320" height = "180"/> -->
</p>
<p align="center">
  <img src="media_files/long_sfc_1.png" width = "400" height = "225"/>
  <img src="media_files/long_sfc_2.png" width = "400" height = "225"/>
  <!-- <img src="files/icra20_1.gif" width = "320" height = "180"/> -->
</p>

- __minco_planner__: It includes the core MINCO-based trajectory optimization modules, covering differential flatness, trajectory parameterization, and nonlinear optimization. The implementation integrates supporting components such as geometric utilities, root finding, convex decomposition (QuickHull), and optimization solvers (LBFGS, SDLP) to generate smooth, dynamically feasible, and collision-free trajectories within the safe corridors.

- __plan_manage__: High-level modules that schedule and call the mapping and planning algorithms. Interfaces for launching the whole system, as well as the configuration files are contained here.

- __system_node__: This is the main ROS node that integrates, schedules, and calls the mapping, corridor generation, and planning algorithms. It handles real-time replanning by regenerating trajectories when new obstacles are detected and manages the overall system execution.

The full pipeline is validated in simulation (Gazebo–ROS–ArduPilot SITL) 

<p align="center">
  <!-- <img src="media_files/minco_trajectory_planner_hardware_1-ezgif.com-video-to-gif-converter.gif" width = "800" height = "225"/> -->
  <img src="media_files/minco_trajectory_planner_simulation_2-ezgif.com-video-to-gif-converter.gif" width = "400" height = "225"/>
  <img src="media_files/obstacle_avoidance_simulation_1.gif" width = "400" height = "225"/>
  <!-- <img src="files/icra20_1.gif" width = "320" height = "180"/> -->
</p>

as well as on hardware with an F450 quadrotor running on a Raspberry Pi 4.

<p align="center">
  <!-- <img src="media_files/minco_trajectory_planner_hardware_1-ezgif.com-video-to-gif-converter.gif" width = "800" height = "225"/> -->
  <img src="media_files/minco_trajectory_planner_hardware_1-ezgif.com-video-to-gif-converter.gif" width = "400" height = "600"/>
  <!-- <img src="media_files/obstacle_avoidance_simulation_1.gif" width = "400" height = "225"/> -->
  <!-- <img src="files/icra20_1.gif" width = "320" height = "180"/> -->
</p>

<p align="center">
  <!-- <img src="media_files/minco_trajectory_planner_hardware_1-ezgif.com-video-to-gif-converter.gif" width = "800" height = "225"/> -->
  <img src="media_files/WhatsApp Video 2026-05-18 at 03.47.21(1).gif" width = "800" height = "600"/>
  <!-- <img src="media_files/obstacle_avoidance_simulation_1.gif" width = "400" height = "225"/> -->
  <!-- <img src="files/icra20_1.gif" width = "320" height = "180"/> -->
</p>


## 3. Repository Structure

```
minco-trajectory-planner/
├── swarm_up.sh  swarm_controller.sh  swarm_commands.sh   launchers (they run docker/scripts/*)
├── Makefile                      make help: docker, docker_real, build, dev, lidar_port, doctor, stop
├── Dockerfile                    stages: base, real (Raspberry Pi), sim (Gazebo + SITL)
├── docker/
│   ├── Makefile  entrypoint.sh   how every step is run (docker or native)
│   └── scripts/                  swarm_up / swarm_controller / swarm_commands, gate.py (topic checks),
│                                 send_command.py, find_lidar.py (which serial port is the LiDAR)
├── config/
│   ├── drones.yaml               drone id -> flight controller address (sim and real)
│   ├── lidar.yaml                LiDAR model, serial port, baud rate (real)
│   ├── sim.yaml                  world, Gazebo window on/off
│   └── planner/mapping_tracking_params.yaml   planner parameters
├── sim/
│   ├── worlds/obstacle_field.sdf the test world (pillars and walls)
│   ├── scripts/make_models.py    builds the simulated drone (ardupilot_gazebo Iris + 2D LiDAR)
│   └── ardupilot/minco.parm      extra SITL parameters
├── drivers/ldlidar/              LD Robot LiDAR driver (STL-27L), from LDROBOT, MIT
├── src/planner/                  the planner node
│   ├── launch/                   mapping_tracking.launch.py, lidar.launch.py
│   ├── include/planner/
│   │   ├── mapping/              occupancy grid from the LiDAR scan
│   │   ├── SFC_generation/       A*, obstacle inflation, safe-flight-corridor polytopes
│   │   ├── minco_planner/        MINCO / GCOPTER trajectory optimisation
│   │   └── Utils/
│   ├── src/integrated_drone_mapping_node_with_drone_tracking.cpp
│   └── scripts/                  plotting
├── media_files/
└── logs/                         output of runs (not committed)
```

### How it fits together
`swarm_up.sh` starts, in this order, one tmux pane each (a step starts when the topics of the previous one flow):

| Step | Simulation (`sim`) | Real drone (`real`, on the Pi) |
|---|---|---|
| Zenoh router | yes | yes |
| Gazebo + ArduPilot SITL | yes | - |
| LiDAR | `ros_gz_bridge`: Gazebo lidar -> `/uav1/scan` | `ldlidar` driver on the serial port -> `/uav1/scan` |
| MAVROS | to SITL, `tcp://127.0.0.1:5760` | to the flight controller, `serial:///dev/ttyAMA0:115200` |
| Checks | `/uav1/state` connected, `local_position/pose`, `local_position/velocity_local`, `/uav1/scan` | same |

The planner reads those topics and publishes velocity setpoints on `/uav1/setpoint_velocity/cmd_vel` (ENU, world frame; MAVROS converts to NED).
It listens on `/uav1/planner/command` (`ARM`, `TAKEOFF [alt]`, `GOTO x y z`, `STOP`, `LAND`, `STATUS`) and reports on `/uav1/planner/status`.

**ROS middleware.** Zenoh (`rmw_zenoh_cpp`) is the default, because DDS multicast discovery chokes on a Wi-Fi mesh; set `RMW=rmw_fastrtps_cpp` for DDS.
The same setting is used in simulation and on the drone. For one drone all nodes run on one computer; Zenoh matters when several drones are linked (not yet supported: single drone for now).

## 4. Use in Your Application

<!-- If you have successfully run the simulation and want to use __minco-trajectory-planner__ in your project,
please explore the files kino_replan.launch or topo_replan.launch.
Important parameters that may be changed in your usage are contained and documented.

Note that in our configuration, the size of depth image is 640x480. 
For higher map fusion efficiency we do downsampling (in kino_algorithm.xml, skip_pixel = 2).
If you use depth images with lower resolution (like 256x144), you might disable the downsampling by setting skip_pixel = 1. Also, the _depth_scaling_factor_ is set to 1000, which may need to be changed according to your device.

Finally, for setup problem, like compilation error caused by different versions of ROS/Eigen, please first refer to existing __issues__, __pull request__, and __Google__ before raising a new issue. Insignificant issue will receive no reply.

-->

## 5. Parameters

Planner parameters are in `config/planner/mapping_tracking_params.yaml`; edit and restart `./swarm_controller.sh` (no rebuild).

|Parameter|Definition|Default|
|---|---|---|
|`auto_start`|`false`: wait for commands. `true`: arm, take off and fly to `goal_*` by itself.|false|
|`takeoff_altitude`|Altitude of the `TAKEOFF` command.|1.5 m|
|`takeoff_tolerance`|The take-off counts as done at altitude minus this.|0.2 m|
|`goal_x/goal_y/goal_z`|Goal used by `auto_start` (`GOTO x y z` overrides it). ENU, origin where the drone armed.|12, 0, 1.5 m|
|`max_vel`|Speed limit of the velocity command.|0.8 m/s|
|`drone_radius_cm`|Drone radius; obstacles are inflated by it.|40 cm|
|`lookahead_time`|The trajectory is checked for obstacles this far ahead; a replan starts when one appears.|2 s|
|`pipeline_step_duration`|How often the map is updated and the trajectory checked.|0.2 s|
|`scan_topic`, `command_topic`, `status_topic`|Topics; empty = `<namespace>/scan`, `<namespace>/planner/command`, `<namespace>/planner/status`.|empty|
|`save_debug_files`, `output_dir`|Write `map.csv`, `planned_traj.csv`, `executed_path.csv`, `grid_path_log.csv` to `output_dir`.|false, `/tmp/minco_planner`|

Compiled in (`src/planner/src/integrated_drone_mapping_node_with_drone_tracking.cpp`): `GRID_W/GRID_H` = 50 m (map size), `RES` = 0.05 m (map resolution).

LiDAR (`config/lidar.yaml`): `model`, `port`, `baudrate`, `scan_direction_ccw`, `angle_crop*`. Drone address (`config/drones.yaml`): `fcu_url` for `sim` and `real`.
