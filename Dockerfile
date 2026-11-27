# Container for genokit: the same Python environment on a laptop, a cluster or the cloud.
#   docker build -t genokit:0.1.0 .
#   docker run --rm -v "$PWD":/work -w /work genokit:0.1.0 run fastq_qc reads.fastq -o qc
#   docker run --rm -p 127.0.0.1:8274:8274 --entrypoint python genokit:0.1.0 /opt/genokit/run_web.py --host 0.0.0.0
FROM python:3.12-slim

# No compilers or system libraries are needed: every dependency ships as a binary wheel.
ENV PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 PIP_NO_CACHE_DIR=1
WORKDIR /opt/genokit

# Dependencies first, so this layer is cached when only the code changes.
COPY requirements.txt requirements-web.txt ./
RUN pip install -r requirements.txt

COPY pyproject.toml README.md LICENSE run_web.py ./
COPY genokit ./genokit
COPY scripts ./scripts
COPY pipelines ./pipelines
RUN pip install --no-deps . && python -m genokit list > /dev/null

# Run as an unprivileged user; mount data under /work.
RUN useradd --create-home genokit && mkdir /work && chown genokit /work
USER genokit
WORKDIR /work
ENTRYPOINT ["python", "-m", "genokit"]
CMD ["list"]
