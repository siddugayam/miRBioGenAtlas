# Portable cross-OS container for miRBioGenAtlas (v2.0.2)
# Runs the standalone web server on http://localhost:8000 and provides
# immediate access to scripts/query_variant.py and scripts/standalone_profiler.py
# without installing any host software.
#
# Build:  docker build -t mirbiogenatlas:2.0.2 .
# Web UI: docker run --rm -p 8000:8000 mirbiogenatlas:2.0.2
# CLI:    docker run --rm mirbiogenatlas:2.0.2 python3 scripts/query_variant.py DICER1 E1705K

FROM python:3.12-slim

WORKDIR /app
COPY . /app

EXPOSE 8000

CMD ["python3", "-m", "http.server", "8000", "--directory", "docs"]
