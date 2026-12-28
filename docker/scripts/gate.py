#!/usr/bin/env python3
"""Topic checklist of the running stack: is MAVROS connected, does the pose / velocity / LiDAR scan arrive, how fast?

    gate.py --ns uav1 --out logs/system/gate.txt     live checklist, rewritten when something changes; writes the file
    gate.py --ns uav1 --once                          one snapshot after a few seconds, exit 1 if something is missing

swarm_up.sh reads the output file to know when to start the next step. Lines:  name=1|0  (and ALL_OK=1 when all are fine).
"""
import argparse
import sys
import time

import rclpy
from geometry_msgs.msg import PoseStamped, TwistStamped
from mavros_msgs.msg import State
from rclpy.node import Node
from rclpy.qos import QoSProfile, ReliabilityPolicy
from sensor_msgs.msg import LaserScan

BEST_EFFORT = QoSProfile(depth=10, reliability=ReliabilityPolicy.BEST_EFFORT)
MIN_HZ = {'pose': 5.0, 'velocity': 5.0, 'scan': 3.0}


class Gate(Node):
    def __init__(self, ns):
        super().__init__('minco_gate')
        self.t = {k: [] for k in MIN_HZ}
        self.connected = False
        self.armed = False
        self.mode = ''
        self.create_subscription(State, '/%s/state' % ns, self.on_state, BEST_EFFORT)
        self.create_subscription(PoseStamped, '/%s/local_position/pose' % ns, lambda m: self.tick('pose'), BEST_EFFORT)
        self.create_subscription(TwistStamped, '/%s/local_position/velocity_local' % ns, lambda m: self.tick('velocity'), BEST_EFFORT)
        self.create_subscription(LaserScan, '/%s/scan' % ns, lambda m: self.tick('scan'), BEST_EFFORT)

    def on_state(self, m):
        self.connected, self.armed, self.mode = m.connected, m.armed, m.mode

    def tick(self, k):
        self.t[k].append(time.monotonic())

    def rate(self, k, window=3.0):
        now = time.monotonic()
        self.t[k] = [x for x in self.t[k] if now - x < window]
        return len(self.t[k]) / window

    def checks(self):
        r = {k: self.rate(k) for k in MIN_HZ}
        c = {'mavros_connected': (self.connected, 'connected=%s armed=%s mode=%s' % (self.connected, self.armed, self.mode or '-'))}
        for k, hz in MIN_HZ.items():
            c[k] = (r[k] >= hz, '%.1f Hz' % r[k])
        return c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ns', default='uav1')
    ap.add_argument('--out')
    ap.add_argument('--once', action='store_true')
    ap.add_argument('--real', action='store_true')
    a = ap.parse_args()

    rclpy.init()
    node = Gate(a.ns)
    start, last, next_check = time.monotonic(), None, time.monotonic() + 1.0
    try:
        while rclpy.ok():
            rclpy.spin_once(node, timeout_sec=0.2)
            if time.monotonic() < next_check:
                continue
            next_check = time.monotonic() + 1.0
            c = node.checks()
            ok = all(v[0] for v in c.values())
            text = ['  [%s] %-16s %s' % ('OK' if v[0] else '..', k, v[1]) for k, v in c.items()]
            key = tuple((k, v[0]) for k, v in c.items())
            if a.out:
                with open(a.out, 'w') as f:
                    f.write(''.join('%s=%d\n' % (k, v[0]) for k, v in c.items()) + 'ALL_OK=%d\n' % ok)
            if a.once:
                if time.monotonic() - start > 6.0:
                    print('\n'.join(text))
                    return 0 if ok else 1
            elif key != last:
                last = key
                print('\n%s  /%s' % (time.strftime('%H:%M:%S'), a.ns))
                print('\n'.join(text), flush=True)
                if ok:
                    print('  -> everything flows: start ./swarm_controller.sh', flush=True)
    except KeyboardInterrupt:
        pass
    finally:
        node.destroy_node()
        if rclpy.ok():
            rclpy.shutdown()


if __name__ == '__main__':
    sys.exit(main())
