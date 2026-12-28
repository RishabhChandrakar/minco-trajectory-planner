"""LD Robot LiDAR driver (STL-27L, LD19, LD06 ...) of the real drone: publishes <namespace>/scan.

  ros2 launch planner lidar.launch.py namespace:=uav1 params_file:=config/lidar.yaml

The serial port and baud rate come from config/lidar.yaml (find them with docker/scripts/find_lidar.py).
"""
import os

import yaml
from launch import LaunchDescription
from launch.actions import DeclareLaunchArgument, OpaqueFunction
from launch.substitutions import LaunchConfiguration
from launch_ros.actions import Node

PRODUCTS = {  # model -> (product_name, measure_point_freq)
    'STL27L': ('LDLiDAR_STL27L', 21600), 'STL26': ('LDLiDAR_STL26', 5000), 'STL06P': ('LDLiDAR_STL06P', 5000),
    'LD19': ('LDLiDAR_LD19', 4500), 'LD06': ('LDLiDAR_LD06', 4500),
}


def _launch(context):
    path = LaunchConfiguration('params_file').perform(context)
    cfg = yaml.safe_load(open(path))
    model = str(cfg.get('model', 'STL27L')).upper()
    product, freq = PRODUCTS[model]
    return [Node(
        package='ldlidar', executable='ldlidar', name='ldlidar', namespace=LaunchConfiguration('namespace'), output='screen',
        parameters=[{
            'product_name': product,
            'topic_name': 'scan',                      # relative: becomes /<namespace>/scan
            'frame_id': cfg.get('frame_id', 'base_laser'),
            'enable_serial_or_network_communication': True,
            'port_name': cfg['port'],
            'port_baudrate': int(cfg['baudrate']),
            'server_ip': '192.168.1.200',
            'server_port': '2000',
            'laser_scan_dir': bool(cfg.get('scan_direction_ccw', True)),
            'enable_angle_crop_func': bool(cfg.get('angle_crop', False)),
            'angle_crop_min': float(cfg.get('angle_crop_min', 135.0)),
            'angle_crop_max': float(cfg.get('angle_crop_max', 225.0)),
            'measure_point_freq': freq,
        }])]


def generate_launch_description():
    default = os.path.join(os.environ.get('MINCO_WS', os.getcwd()), 'config', 'lidar.yaml')
    return LaunchDescription([
        DeclareLaunchArgument('params_file', default_value=default),
        DeclareLaunchArgument('namespace', default_value='uav1'),
        OpaqueFunction(function=_launch),
    ])
