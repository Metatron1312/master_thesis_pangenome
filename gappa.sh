#!/bin/bash

# ============================================================
# CẤU HÌNH
# ============================================================

# Thư mục chứa file placement.jplace
INPUT_DIR="/Users/shinra/Bioinformatics/WGS_AMR/data_pasteur/phylogenetic_placement/apples_output"

# Thư mục output
OUTPUT_DIR="${INPUT_DIR}/grafted"
mkdir -p "${OUTPUT_DIR}"

# Docker image Gappa
GAPPA_IMAGE="quay.io/biocontainers/gappa:0.9.0--h077b44d_0"

# ============================================================
# CHẠY GAPPA GRAFT
# ============================================================

echo "============================================================"
echo "GHÉP MẪU MỚI VÀO CÂY (GAPPA GRAFT)"
echo "============================================================"
echo "Thời gian bắt đầu: $(date)"
echo ""

docker run --rm \
    -v "${INPUT_DIR}:/data/input:ro" \
    -v "${OUTPUT_DIR}:/data/output" \
    "${GAPPA_IMAGE}" \
    gappa examine graft \
    --jplace-path /data/input/placement.jplace \
    --out-dir /data/output \
    --file-prefix grafted_tree \
    --fully-resolve

echo ""
echo "Thời gian kết thúc: $(date)"
echo ""
echo "Kiểm tra output tại: ${OUTPUT_DIR}"
ls -lh "${OUTPUT_DIR}"
