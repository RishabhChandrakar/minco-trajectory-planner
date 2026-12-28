import os

from launch import LaunchDescription
from launch.actions import DeclareLaunchArgument
from launch.substitutions import LaunchConfiguration
from launch_ros.actions import Node


def generate_launch_description():
    # The parameter file lives in the repository (config/planner/), so edits apply on restart. MINCO_WS is set by the
    # container / docker/entrypoint.sh.
    default_params = os.path.join(os.environ.get('MINCO_WS', os.getcwd()), 'config', 'planner', 'mapping_tracking_params.yaml')

    return LaunchDescription([
        DeclareLaunchArgument('params_file', default_value=default_params),
        DeclareLaunchArgument('namespace', default_value='/uav1', description='MAVROS namespace of the drone, with the leading slash'),
        Node(
            package='planner',
            executable='integrated_drone_mapping_node_with_drone_tracking',
            name='integrated_mapping_sfc_gcopter',
            output='screen',
            parameters=[LaunchConfiguration('params_file'), {'namespace': LaunchConfiguration('namespace')}],
        ),
    ])
