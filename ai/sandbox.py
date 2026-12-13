"""Host launcher for one disposable inference worker on local Docker Desktop."""
import hashlib
import json
import threading
import os
from pathlib import Path
import re
import secrets
import selectors
import shutil
import subprocess
import tempfile
import time

LIMIT = 32768


def command(docker, name, image):
    return [*docker, "run", "--name", name, "--pull=never", "--rm", "-i",
            "--network=none", "--read-only", "--cap-drop=ALL",
            "--security-opt=no-new-privileges", "--user=65534:65534",
            "--pids-limit=64", "--memory=6g", "--memory-swap=6g", "--cpus=2",
            "--ulimit=core=0", "--log-driver=none", "--no-healthcheck",
            "--ipc=none", "--tmpfs=/tmp:rw,noexec,nosuid,nodev,size=64m",
            "--env=HOME=/tmp", image]


def capture(process):
    end = time.monotonic() + 300
    data = bytearray()
    with selectors.DefaultSelector() as poll:
        poll.register(process.stdout, selectors.EVENT_READ)
        while True:
            if not poll.select(max(0, end - time.monotonic())):
                raise TimeoutError
            chunk = os.read(process.stdout.fileno(), 4096)
            if not chunk:
                break
            data.extend(chunk)
            if len(data) > LIMIT or time.monotonic() >= end:
                raise ValueError("Worker exceeded limit")
    if process.wait(timeout=max(0, end - time.monotonic())):
        raise RuntimeError("Worker failed")
    return data.decode()


WEIGHTS = Path(__file__).with_name("model.gguf")


def model_digest():
    if WEIGHTS.is_symlink() or not WEIGHTS.is_file():
        raise ValueError("Missing regular ai/model.gguf")
    digest = hashlib.sha256()
    with WEIGHTS.open("rb") as weights:
        if weights.peek(4)[:4] != b"GGUF":
            raise ValueError("Invalid GGUF")
        for block in iter(lambda: weights.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def feed(pipe, prompt, digest):
    try:
        with pipe, WEIGHTS.open("rb") as weights:
            pipe.write((digest + "\n" + json.dumps(prompt) + "\n").encode())
            shutil.copyfileobj(weights, pipe, 1024 * 1024)
    except BrokenPipeError:
        pass


def infer(image, prompt, digest=None):
    if not re.fullmatch("sha256:[a-f0-9]{64}", image):
        raise ValueError("Use an immutable local image ID")
    sockets = [Path.home() / ".docker" / sub / "docker.sock" for sub in ("run", "desktop")]
    socket = next((s for s in sockets if s.is_socket()), None)
    if not socket:
        raise RuntimeError("Local Docker Desktop socket unavailable")
    with tempfile.TemporaryDirectory() as config:
        # Ignore inherited contexts, proxy settings, credentials and remote builders.
        docker = [shutil.which("docker") or "docker", "--config", config, "--host", f"unix://{socket}"]
        env = {"PATH": os.defpath, "HOME": config}
        def query(*args):
            return subprocess.check_output([*docker, *args], env=env, stderr=subprocess.DEVNULL,
                                           timeout=20, text=True).strip()
        info = json.loads(query("info", "--format", "{{json .}}"))
        if (info["OperatingSystem"] != "Docker Desktop" or info["OSType"] != "linux"
                or not any("seccomp" in s for s in info["SecurityOptions"])
                or info.get("MemoryLimit") is not True):
            raise RuntimeError("Requires Docker Desktop Linux VM with seccomp and memory limits")
        if json.loads(query("image", "inspect", "--format", "{{json .Config.Volumes}}", image)):
            raise RuntimeError("Worker images may not declare volumes")
        name = "arraylens-" + secrets.token_hex(12)
        with subprocess.Popen(command(docker, name, image), env=env, stdin=subprocess.PIPE,
                              stdout=subprocess.PIPE, stderr=subprocess.DEVNULL) as process:
            try:
                if digest:
                    threading.Thread(target=feed, args=(process.stdin, prompt, digest), daemon=True).start()
                else:
                    process.stdin.write(prompt.encode())
                    process.stdin.close()
                return capture(process)
            except BaseException:
                process.kill()
                subprocess.run([*docker, "rm", "-f", name], env=env, timeout=20,
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                raise
