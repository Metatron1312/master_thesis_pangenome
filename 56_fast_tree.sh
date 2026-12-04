#!/bin/bash

# ============================================================
# CẤU HÌNH
# ============================================================

REF_DIR="/Users/shinra/Bioinformatics/WGS_AMR/data_public/phylogenetic/iqtree/core_genome"
REF_ALN="${REF_DIR}/core_genome_aln.fa"
REF_TREE="${REF_DIR}/core_genome_tree.treefile"
OUTPUT_DIR="/Users/shinra/Bioinformatics/WGS_AMR/data_pasteur/phylogenetic_placement/apples_output"
mkdir -p "${OUTPUT_DIR}"
BACKBONE_TREE="${OUTPUT_DIR}/minimum_evo_backbone.nwk"
TREE_LOG="${OUTPUT_DIR}/tree.log"
FASTTREE_IMAGE="quay.io/biocontainers/fasttree:2.2.0--h7b50bb2_1"

# ============================================================
# KIỂM TRA INPUT
# ============================================================

echo "============================================================"
echo "BƯỚC 1: TỐI ƯU BRANCH LENGTH BẰNG FASTTREE"
echo "============================================================"
echo "Thời gian bắt đầu: $(date)"
echo ""

if [ ! -f "${REF_ALN}" ]; then
    echo "LỖI: Không tìm thấy file alignment: ${REF_ALN}"
    exit 1
fi

if [ ! -f "${REF_TREE}" ]; then
    echo "LỖI: Không tìm thấy file tree: ${REF_TREE}"
    exit 1
fi

echo "File alignment: ${REF_ALN}"
echo "Kích thước: $(ls -lh "${REF_ALN}" | awk '{print $5}')"
echo "File tree: ${REF_TREE}"
echo "Thư mục output: ${OUTPUT_DIR}"
echo ""

# ============================================================
# CHẠY FASTTREE (TRUYỀN FILE LÀM ĐỐI SỐ)
# ============================================================

echo "Đang chạy FastTree..."
echo ""

docker run --rm \
    -v "${REF_DIR}:/data/ref:ro" \
    -v "${OUTPUT_DIR}:/data/output" \
    "${FASTTREE_IMAGE}" \
    FastTreeMP -nosupport -nt -nome -noml \
    -log /data/output/tree.log \
    -intree /data/ref/core_genome_tree.treefile \
    /data/ref/core_genome_aln.fa \
    > "${BACKBONE_TREE}"

# ============================================================
# KIỂM TRA OUTPUT
# ============================================================

echo ""
echo "============================================================"
echo "KIỂM TRA OUTPUT"
echo "============================================================"

if [ -f "${BACKBONE_TREE}" ] && [ -s "${BACKBONE_TREE}" ]; then
    echo "Đã tạo: ${BACKBONE_TREE}"
    echo "Kích thước: $(ls -lh "${BACKBONE_TREE}" | awk '{print $5}')"
    
    echo ""
    echo "5 dòng đầu:"
    head -5 "${BACKBONE_TREE}"
else
    echo "LỖI: Không tạo được backbone tree (file rỗng)"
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
echo "File input: ${REF_TREE}"
echo "File output: ${BACKBONE_TREE}"
echo "Log: ${TREE_LOG}"
echo ""
echo "Bước tiếp theo: Chạy APPLES với backbone tree mới"
