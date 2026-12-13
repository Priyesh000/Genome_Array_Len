"""Fail closed unless the Linux worker has only loopback and no external route."""
import errno
import os
from pathlib import Path
import socket

for _, interface in socket.if_nameindex():
    if interface != "lo" and int(Path("/sys/class/net", interface, "flags").read_text(), 16) & 1:
        raise RuntimeError("Unexpected active interface")
if len(Path("/proc/net/route").read_text().splitlines()) > 1:
    raise RuntimeError("Unexpected IPv4 route")
# Documentation-only IPs. No application payload, DNS query or real service.
for family, address in ((socket.AF_INET, "192.0.2.1"), (socket.AF_INET6, "2001:db8::1")):
    try:
        with socket.socket(family, socket.SOCK_STREAM) as probe:
            probe.settimeout(1)
            status = probe.connect_ex((address, 443))
    except OSError as exc:
        status = exc.errno
    if status not in {errno.ENETUNREACH, errno.EAFNOSUPPORT, errno.EADDRNOTAVAIL, errno.EACCES}:
        raise RuntimeError("Cannot verify network isolation")
if os.getuid() == 0 or Path("/var/run/docker.sock").exists():
    raise RuntimeError("Unsafe worker privileges")
