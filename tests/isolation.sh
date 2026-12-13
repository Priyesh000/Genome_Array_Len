#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../ai"
# Synthetic probe, no local build context or model required.
image=$(docker build --network=none -q - <<'DOCKER'
FROM python:3.11-bullseye
COPY <<'PY' /probe.py
import sys, os, socket
from pathlib import Path
assert os.getuid() == 65534
assert not Path('/var/run/docker.sock').exists()
assert os.statvfs('/').f_flag & os.ST_RDONLY
assert len(Path('/proc/net/route').read_text().splitlines()) == 1
for _, name in socket.if_nameindex():
    if name != 'lo':
        assert not (int(Path('/sys/class/net', name, 'flags').read_text(), 16) & 1)
status = Path('/proc/self/status').read_text()
assert 'NoNewPrivs:\t1' in status and 'Seccomp:\t2' in status
assert 'CapEff:\t0000000000000000' in status
assert 'OPENAI_API_KEY' not in os.environ
assert sys.stdin.read() == 'synthetic'
print('Offline synthetic isolation probe passed')
PY
ENTRYPOINT ["python3","-B","/probe.py"]
DOCKER
)
OPENAI_API_KEY=canary python3 -c 'import sandbox, sys; print(sandbox.infer(sys.argv[1], "synthetic"))' "$image"
