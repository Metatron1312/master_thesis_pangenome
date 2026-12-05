#!/bin/bash

# ============================================================
# CẤU HÌNH
# ============================================================

# Thư mục chứa dữ liệu
REF_DIR="/Users/shinra/Bioinformatics/WGS_AMR/data_public/phylogenetic/iqtree/core_genome"
QUERY_DIR="/Users/shinra/Bioinformatics/WGS_AMR/data_pasteur/phylogenetic_placement"
OUTPUT_DIR="${QUERY_DIR}/apples_output"

# File input
REF_ALN="${REF_DIR}/core_genome_aln.fa"
QUERY_ALN="${QUERY_DIR}/query_keeplength.fa"
BACKBONE_TREE="${OUTPUT_DIR}/minimum_evo_backbone.nwk"

# File output
PLACEMENT_OUT="${OUTPUT_DIR}/placement.jplace"

# ============================================================
# KIỂM TRA INPUT
# ============================================================

echo "============================================================"
echo "BƯỚC 2: CHẠY APPLES"
echo "============================================================"
echo "Thời gian bắt đầu: $(date)"
echo ""

if [ ! -f "${REF_ALN}" ]; then
    echo "LỖI: Không tìm thấy reference alignment: ${REF_ALN}"
    exit 1
fi

if [ ! -f "${QUERY_ALN}" ]; then
    echo "LỖI: Không tìm thấy query alignment: ${QUERY_ALN}"
    exit 1
fi

if [ ! -f "${BACKBONE_TREE}" ]; then
    echo "LỖI: Không tìm thấy backbone tree: ${BACKBONE_TREE}"
    exit 1
fi

echo "Reference alignment: ${REF_ALN}"
echo "Query alignment: ${QUERY_ALN}"
echo "Backbone tree: ${BACKBONE_TREE}"
echo ""

# ============================================================
# KIỂM TRA APPLES
# ============================================================

echo "Kiểm tra APPLES..."
if ! command -v run_apples.py &> /dev/null; then
    echo "LỖI: APPLES chưa được cài đặt!"
    echo "Cài đặt bằng lệnh: pip install apples"
    exit 1
fi

echo "APPLES đã được cài đặt."
echo ""

# ============================================================
# CHẠY APPLES
# ============================================================

echo "Đang chạy APPLES..."
echo ""

run_apples.py \
    -s "${REF_ALN}" \
    -q "${QUERY_ALN}" \
    -t "${BACKBONE_TREE}" \
    -o "${PLACEMENT_OUT}"

# ============================================================
# KIỂM TRA OUTPUT
# ============================================================

echo ""
echo "============================================================"
echo "KIỂM TRA OUTPUT"
echo "============================================================"

if [ -f "${PLACEMENT_OUT}" ]; then
    echo "Đã tạo: ${PLACEMENT_OUT}"
    echo "Kích thước: $(ls -lh "${PLACEMENT_OUT}" | awk '{print $5}')"
    
    echo ""
    echo "5 dòng đầu:"
    head -5 "${PLACEMENT_OUT}"
else
    echo "LỖI: Không tạo được placement file"
    exit 1
fi

echo ""
echo "Thời gian kết thúc: $(date)"
echo ""

# ============================================================
# TÓM TẮT
# ============================================================

echo "============================================================"
echo "TÓM TẮT"
echo "============================================================"
echo "File input:"
echo "  - Reference alignment: ${REF_ALN}"
echo "  - Query alignment: ${QUERY_ALN}"
echo "  - Backbone tree: ${BACKBONE_TREE}"
echo "File output: ${PLACEMENT_OUT}"
echo ""
echo "Bước tiếp theo: Phân tích kết quả placement"
