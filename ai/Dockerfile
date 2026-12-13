FROM python:3.11-bullseye
RUN CMAKE_BUILD_PARALLEL_LEVEL=3 CMAKE_ARGS="-DGGML_NATIVE=OFF" pip install --no-cache-dir llama-cpp-python==0.3.16
COPY isolation.py /isolation.py
COPY worker.py /worker.py
USER 65534:65534
ENTRYPOINT ["python3","-I","-B","/worker.py"]
