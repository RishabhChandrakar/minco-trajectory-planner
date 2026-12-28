#!/usr/bin/env python3
"""Read one value of a config file for the shell scripts and the Makefile.

    cfg.py sim gui                   -> config/sim.yaml, key gui
    cfg.py drone 1 sim fcu_url       -> config/drones.yaml, drone 1, section sim, key fcu_url
Prints nothing (exit 1) if the value is missing.
"""
import os
import sys

import yaml

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))


def main(a):
    try:
        if a[0] == 'drone':
            v = yaml.safe_load(open(os.path.join(ROOT, 'config', 'drones.yaml')))['drones'][int(a[1])][a[2]][a[3]]
        else:
            v = yaml.safe_load(open(os.path.join(ROOT, 'config', a[0] + '.yaml')))[a[1]]
    except (KeyError, IndexError, TypeError, OSError, ValueError):
        return 1
    print(str(v).lower() if isinstance(v, bool) else v)
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
