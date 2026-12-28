#!/usr/bin/env python3
"""Send a command to the planner node, or show its status.

    send_command.py --ns uav1 ARM
    send_command.py --ns uav1 TAKEOFF 1.5
    send_command.py --ns uav1 GOTO 12 0 1.5
    send_command.py --ns uav1 LAND | STOP
    send_command.py --ns uav1 STATUS            print the current status once
    send_command.py --ns uav1 --follow          print the status every time it changes (the status screen)
"""
import argparse
import sys
import time

import rclpy
from rclpy.node import Node
from rclpy.qos import QoSProfile
from std_msgs.msg import String


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ns', default='uav1')
    ap.add_argument('--follow', action='store_true')
    ap.add_argument('command', nargs='*')
    a = ap.parse_args()
    cmd = ' '.join(a.command).strip()
    if not cmd and not a.follow:
        ap.error('give a command (ARM, TAKEOFF [alt], GOTO x y z, LAND, STOP, STATUS) or --follow')

    rclpy.init()
    node = Node('minco_command')
    qos = QoSProfile(depth=10)
    status = {'text': None}
    node.create_subscription(String, '/%s/planner/status' % a.ns, lambda m: status.update(text=m.data), qos)
    pub = node.create_publisher(String, '/%s/planner/command' % a.ns, qos)

    if a.follow:
        shown = None
        try:
            while rclpy.ok():
                rclpy.spin_once(node, timeout_sec=0.5)
                if status['text'] and status['text'] != shown:
                    shown = status['text']
                    print('%s  %s' % (time.strftime('%H:%M:%S'), shown), flush=True)
        except KeyboardInterrupt:
            pass
        return 0

    verb = cmd.split()[0].upper()
    if verb != 'STATUS':
        end = time.monotonic() + 8.0     # wait until the planner node is there (discovery)
        while pub.get_subscription_count() == 0 and time.monotonic() < end:
            rclpy.spin_once(node, timeout_sec=0.1)
        if pub.get_subscription_count() == 0:
            print('no planner node listening on /%s/planner/command: run ./swarm_controller.sh first' % a.ns)
            return 2
        pub.publish(String(data=cmd))
        for _ in range(5):
            rclpy.spin_once(node, timeout_sec=0.1)
        print('sent: %s' % cmd)
    end = time.monotonic() + (6.0 if verb == 'STATUS' else 0.0)
    while verb == 'STATUS' and status['text'] is None and time.monotonic() < end:
        rclpy.spin_once(node, timeout_sec=0.2)
    if verb == 'STATUS':
        print(status['text'] or 'no status received (is ./swarm_controller.sh running?)')
        return 0 if status['text'] else 2
    return 0


if __name__ == '__main__':
    sys.exit(main())
