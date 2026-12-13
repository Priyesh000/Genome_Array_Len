"""Load one verified GGUF into anonymous memory, then handle one prompt."""
import hashlib
import os
import runpy
import sys

runpy.run_path("/isolation.py")
from llama_cpp import Llama

source = sys.stdin.buffer
expected = source.readline(66).strip().decode("ascii")
prompt = source.readline(8194)
if not 0 < len(prompt) <= 8193 or not prompt.endswith(b"\n"):
    raise SystemExit(1)
import json
message = json.loads(prompt)
fd = os.memfd_create("weights")
digest = hashlib.sha256()
with os.fdopen(fd, "wb", closefd=False) as weights:
    while block := source.read(1024 * 1024):
        digest.update(block)
        weights.write(block)
if digest.hexdigest() != expected:
    raise SystemExit(1)
model = Llama(model_path=f"/proc/self/fd/{fd}", n_ctx=4096, n_threads=2, verbose=False)
result = model.create_chat_completion(
    messages=[{"role": "user", "content": message}], max_tokens=512, temperature=0.2)
runpy.run_path("/isolation.py")
print(result["choices"][0]["message"]["content"])
