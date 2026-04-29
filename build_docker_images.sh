#!/usr/bin/env bash
set -euo pipefail

docker build -f docker/scanpy.Dockerfile -t scrna-nextflow-scanpy:0.1.0 .
docker build -f docker/seurat.Dockerfile -t scrna-nextflow-seurat:0.1.0 .
docker build -f docker/report.Dockerfile -t scrna-nextflow-report:0.1.0 .
