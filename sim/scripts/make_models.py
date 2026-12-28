#!/usr/bin/env python3
"""Make the simulated drone: the ardupilot_gazebo Iris plus a 2D LiDAR on top. Run by `make _gazebo` before Gazebo starts.

The Iris of ardupilot_gazebo (iris_with_ardupilot) is copied into ~/.minco/models/iris_with_lidar with one extra link
(lidar_link, a 360 degree 2D gpu_lidar like the real STL-27L) fixed to its base_link. The LiDAR publishes the Gazebo topic
<scan_topic> (default /uav1/scan); ros_gz_bridge turns it into the ROS topic of the same name.

    make_models.py [--scan-topic /uav1/scan] [--out ~/.minco/models]
"""
import argparse
import os
import sys

LIDAR = """
    <!-- 2D LiDAR (STL-27L like): 360 deg, 10 Hz, 0.2 .. 20 m. Above the propellers, so its plane is free of the airframe. -->
    <link name="lidar_link">
      <pose>0 0 0.30 0 0 0</pose>
      <inertial>
        <mass>0.05</mass>
        <inertia><ixx>1e-5</ixx><iyy>1e-5</iyy><izz>1e-5</izz></inertia>
      </inertial>
      <sensor name="lidar" type="gpu_lidar">
        <topic>{topic}</topic>
        <gz_frame_id>lidar_link</gz_frame_id>
        <update_rate>10</update_rate>
        <always_on>1</always_on>
        <visualize>false</visualize>
        <lidar>
          <scan>
            <horizontal>
              <samples>720</samples>
              <resolution>1</resolution>
              <min_angle>-3.14159</min_angle>
              <max_angle>3.14159</max_angle>
            </horizontal>
            <vertical>
              <samples>1</samples>
              <resolution>1</resolution>
              <min_angle>0</min_angle>
              <max_angle>0</max_angle>
            </vertical>
          </scan>
          <range>
            <min>0.2</min>
            <max>20.0</max>
            <resolution>0.01</resolution>
          </range>
          <noise>
            <type>gaussian</type>
            <mean>0.0</mean>
            <stddev>0.01</stddev>
          </noise>
        </lidar>
      </sensor>
    </link>
    <joint name="lidar_joint" type="fixed">
      <parent>iris_with_standoffs::base_link</parent>
      <child>lidar_link</child>
    </joint>
"""

CONFIG = """<?xml version="1.0"?>
<model>
  <name>iris_with_lidar</name>
  <version>1.0</version>
  <sdf version="1.9">model.sdf</sdf>
  <description>ardupilot_gazebo Iris with a 2D LiDAR (minco-trajectory-planner)</description>
</model>
"""


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--scan-topic', default=os.environ.get('MINCO_SCAN_TOPIC', '/uav1/scan'))
    ap.add_argument('--out', default=os.path.expanduser('~/.minco/models'))
    ap.add_argument('--ardupilot-gazebo', default=os.environ.get('ARDUPILOT_GAZEBO', '/opt/ardupilot_gazebo'))
    args = ap.parse_args()

    src = os.path.join(args.ardupilot_gazebo, 'models', 'iris_with_ardupilot', 'model.sdf')
    if not os.path.exists(src):
        sys.exit('make_models: %s not found (ARDUPILOT_GAZEBO=%s)' % (src, args.ardupilot_gazebo))
    sdf = open(src).read()
    if sdf.count('<model name="iris_with_ardupilot">') != 1 or '</model>' not in sdf:
        sys.exit('make_models: unexpected layout of %s' % src)
    sdf = sdf.replace('<model name="iris_with_ardupilot">', '<model name="iris_with_lidar">')
    end = sdf.rindex('</model>')
    sdf = sdf[:end] + LIDAR.format(topic=args.scan_topic) + sdf[end:]

    out = os.path.join(args.out, 'iris_with_lidar')
    os.makedirs(out, exist_ok=True)
    open(os.path.join(out, 'model.sdf'), 'w').write(sdf)
    open(os.path.join(out, 'model.config'), 'w').write(CONFIG)
    print('make_models: %s (lidar topic %s)' % (out, args.scan_topic))


if __name__ == '__main__':
    main()
