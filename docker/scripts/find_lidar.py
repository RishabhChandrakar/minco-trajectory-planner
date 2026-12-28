#!/usr/bin/env python3
"""Find which serial port the LiDAR (and the flight controller) is on. Standard library only, run it on the Pi itself:

    python3 docker/scripts/find_lidar.py            probe every real serial port
    python3 docker/scripts/find_lidar.py --seconds 3 --verbose

It lists every serial device (USB adapters and GPIO UARTs), opens each at the usual baud rates and looks at the bytes:
  - LD Robot LiDAR (LD06 / LD19 / STL-06P / STL-26 / STL-27L): 47-byte frames that start 0x54 0x2C
  - MAVLink flight controller: frames that start 0xFD (v2) or 0xFE (v1)
It prints the line to put into config/lidar.yaml. A port is skipped if another program has it open (stop the LiDAR driver or
MAVROS first). Reading is passive: nothing is ever written to a port.
"""
import argparse
import glob
import os
import select
import sys
import termios
import time

BAUDS = [("921600", termios.B921600), ("230400", termios.B230400), ("115200", termios.B115200), ("57600", termios.B57600)]
LD_FRAME = 47          # bytes per LD Robot point packet
LD_HEAD = b"\x54\x2c"
PATTERNS = ("/dev/ttyUSB*", "/dev/ttyACM*", "/dev/ttyAMA*", "/dev/ttyS*", "/dev/ttyTHS*")


def real_ports():
    """Serial ports that have hardware behind them (the many empty /dev/ttyS* of a PC are skipped)."""
    ports = []
    for pattern in PATTERNS:
        for dev in sorted(glob.glob(pattern)):
            base = os.path.basename(dev)
            if not os.path.exists("/sys/class/tty/%s/device" % base):
                continue
            try:      # legacy ttyS ports without a UART behind them report type 0
                if int(open("/sys/class/tty/%s/type" % base).read()) == 0:
                    continue
            except (OSError, ValueError):
                pass
            ports.append(dev)
    return ports


def describe(dev):
    """USB vendor / product text, or 'GPIO UART' for the Pi's own UARTs."""
    base = os.path.basename(dev)
    node = os.path.realpath("/sys/class/tty/%s/device" % base)
    for _ in range(6):
        vendor, product = (os.path.join(node, n) for n in ("manufacturer", "product"))
        if os.path.exists(product):
            def read(p):
                try:
                    return open(p).read().strip()
                except OSError:
                    return ""
            return "USB: %s %s" % (read(vendor), read(product))
        node = os.path.dirname(node)
    return "GPIO / on-board UART" if base.startswith(("ttyAMA", "ttyS", "ttyTHS")) else "serial"


def read_bytes(dev, speed, seconds):
    """Passive read of what arrives for `seconds`. Returns None if the port cannot be opened."""
    try:
        fd = os.open(dev, os.O_RDONLY | os.O_NOCTTY | os.O_NONBLOCK)
    except OSError as e:
        return None, str(e)
    try:
        attrs = termios.tcgetattr(fd)
        attrs[0] = 0                                    # iflag: raw
        attrs[1] = 0                                    # oflag
        attrs[2] = termios.CS8 | termios.CREAD | termios.CLOCAL
        attrs[3] = 0                                    # lflag: no echo, no line mode
        attrs[4] = attrs[5] = speed
        attrs[6][termios.VMIN], attrs[6][termios.VTIME] = 0, 0
        termios.tcsetattr(fd, termios.TCSANOW, attrs)
        termios.tcflush(fd, termios.TCIFLUSH)
        data, end = b"", time.time() + seconds
        while time.time() < end:
            ready, _, _ = select.select([fd], [], [], 0.1)
            if ready:
                data += os.read(fd, 4096)
        return data, ""
    except (OSError, termios.error) as e:
        return None, str(e)
    finally:
        os.close(fd)


def is_ld_lidar(data):
    """0x54 0x2C at one place and again one frame (47 bytes) later, at least 3 times."""
    hits = sum(1 for i in range(len(data) - LD_FRAME - 1)
               if data[i:i + 2] == LD_HEAD and data[i + LD_FRAME:i + LD_FRAME + 2] == LD_HEAD)
    return hits >= 3


def is_mavlink(data):
    """A MAVLink v2 (0xFD) or v1 (0xFE) frame whose length byte lands on the next start byte, twice."""
    for start in (0xFD, 0xFE):
        hdr, extra = (10, 2) if start == 0xFD else (6, 2)    # header size (with start byte), CRC size
        hits = 0
        for i in range(len(data) - 300):
            if data[i] != start:
                continue
            nxt = i + hdr + data[i + 1] + extra
            if nxt < len(data) and data[nxt] == start:
                hits += 1
        if hits >= 2:
            return True
    return False


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seconds", type=float, default=2.5, help="listening time per port and baud rate (default 2.5)")
    ap.add_argument("--verbose", action="store_true", help="show every port/baud tried")
    args = ap.parse_args()

    ports = real_ports()
    if not ports:
        print("No serial ports found (no /dev/ttyUSB*, ttyACM*, ttyAMA*). Is the LiDAR plugged in? Is the GPIO UART enabled?")
        return 1

    print("Serial ports found:")
    for dev in ports:
        print("  %-16s %s" % (dev, describe(dev)))
    print("\nListening (%.1f s per port and baud rate, nothing is written) ..." % args.seconds)

    lidar, fcu = [], []
    for dev in ports:
        for name, speed in BAUDS:
            data, err = read_bytes(dev, speed, args.seconds)
            if data is None:
                print("  %-16s skipped: %s%s" % (dev, err, "  (in use by another program?)" if "Busy" in err or "denied" in err else ""))
                break
            if args.verbose:
                print("  %-16s %-7s %5d bytes" % (dev, name, len(data)))
            if is_ld_lidar(data):
                lidar.append((dev, name))
                break
            if is_mavlink(data):
                fcu.append((dev, name))
                break

    print()
    for dev, baud in lidar:
        print("LiDAR             : %s at %s baud   (%s)" % (dev, baud, describe(dev)))
    for dev, baud in fcu:
        print("Flight controller : %s at %s baud   (%s)" % (dev, baud, describe(dev)))
    if not lidar:
        print("LiDAR             : not found. Check power and wiring, that the port is not busy (stop the lidar driver / MAVROS), "
              "and try --seconds 5. Some ports may need `sudo` or the `dialout` group.")
    if not fcu:
        print("Flight controller : not seen (it only streams after MAVROS asks, or its telemetry port is off). Not a problem for the LiDAR.")
    if lidar:
        dev, baud = lidar[0]
        print("\nPut this in config/lidar.yaml:\n  port: %s\n  baudrate: %s" % (dev, baud))
    return 0 if lidar else 2


if __name__ == "__main__":
    sys.exit(main())
