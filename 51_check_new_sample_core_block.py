import os
import subprocess
import json

# ============================================================
# CẤU HÌNH
# ============================================================

NEW_SAMPLE_FASTA = "/Users/shinra/Bioinformatics/WGS_AMR/data_pasteur/combined_contigs/AB_Precipitated_Purple_20.final.complete.fasta"
GRAPH_JSON = "/Users/shinra/Bioinformatics/WGS_AMR/data_public/pangraph_106_samples_with_refseq/graph_and_stats/pangenome_106_strains_with_refseq.json"
CORE_BLOCKS_FILE = "/Users/shinra/Bioinformatics/WGS_AMR/data_public/phylogenetic/iqtree/core_genome/core_blocks.txt"
OUTPUT_DIR = "/Users/shinra/Bioinformatics/WGS_AMR/data_pasteur/phylogenetic_placement"
os.makedirs(OUTPUT_DIR, exist_ok=True)

# ============================================================
# BƯỚC 1: ĐỌC CORE BLOCK
# ============================================================

with open(CORE_BLOCKS_FILE) as f:
    core_blocks = [line.strip() for line in f if line.strip()]

print(f"Số core block: {len(core_blocks)}")

# ============================================================
# BƯỚC 2: TRÍCH XUẤT CONSENSUS
# ============================================================

with open(GRAPH_JSON) as f:
    graph = json.load(f)

blocks = graph['blocks']
consensus_file = os.path.join(OUTPUT_DIR, "core_blocks_consensus.fa")

with open(consensus_file, "w") as f:
    for block_id in core_blocks:
        block = blocks.get(str(block_id))
        if block:
            consensus = block.get('consensus', '')
            if consensus:
                f.write(f">{block_id}\n{consensus}\n")

print(f"Đã lưu consensus: {consensus_file}")

# ============================================================
# BƯỚC 3: TẠO BLAST DATABASE
# ============================================================

blast_db = os.path.join(OUTPUT_DIR, "core_blocks_db")
subprocess.run([
    "makeblastdb",
    "-in", consensus_file,
    "-dbtype", "nucl",
    "-out", blast_db
], check=True, capture_output=True)

print(f"Đã tạo BLAST database: {blast_db}")

# ============================================================
# BƯỚC 4: CHẠY BLAST VỚI NGƯỠNG ĐÚNG
# ============================================================

blast_output = os.path.join(OUTPUT_DIR, "blast_results_fixed.tsv")

# Chạy BLAST: query là consensus, subject là mẫu mới
# max_target_seqs = 100 (để lấy nhiều kết quả)
# evalue = 1e-10
# pident >= 80
subprocess.run([
    "blastn",
    "-query", consensus_file,
    "-subject", NEW_SAMPLE_FASTA,
    "-out", blast_output,
    "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore",
    "-evalue", "1e-10",
    "-max_target_seqs", "100"
], check=True, capture_output=True)

print(f"Đã chạy BLAST: {blast_output}")

# ============================================================
# BƯỚC 5: PHÂN TÍCH KẾT QUẢ
# ============================================================

# Đọc kết quả BLAST
blocks_found = {}
with open(blast_output) as f:
    for line in f:
        parts = line.strip().split('\t')
        if len(parts) < 12:
            continue
        
        qseqid = parts[0]  # block ID
        sseqid = parts[1]  # contig của mẫu mới
        pident = float(parts[2])
        length = int(parts[3])
        evalue = float(parts[10])
        bitscore = float(parts[11])
        
        # Lấy block có bitscore cao nhất
        if qseqid not in blocks_found or bitscore > blocks_found[qseqid]['bitscore']:
            blocks_found[qseqid] = {
                'pident': pident,
                'length': length,
                'bitscore': bitscore,
                'sseqid': sseqid,
            }

n_found = len(blocks_found)
n_total = len(core_blocks)
percent = n_found / n_total * 100

print(f"\nSố core block tìm thấy: {n_found}/{n_total} ({percent:.1f}%)")

# ============================================================
# BƯỚC 6: PHÂN TÍCH CHI TIẾT
# ============================================================

high_identity = sum(1 for b in blocks_found.values() if b['pident'] >= 95)
medium_identity = sum(1 for b in blocks_found.values() if 80 <= b['pident'] < 95)

print(f"\nPhân loại theo identity:")
print(f"  Identity >= 95%: {high_identity} block")
print(f"  Identity 80-95%: {medium_identity} block")

# ============================================================
# BƯỚC 7: LƯU KẾT QUẢ
# ============================================================

found_file = os.path.join(OUTPUT_DIR, "blocks_found_fixed.txt")
with open(found_file, "w") as f:
    for block_id in sorted(blocks_found.keys()):
        f.write(f"{block_id}\n")

not_found = set(core_blocks) - set(blocks_found.keys())
not_found_file = os.path.join(OUTPUT_DIR, "blocks_not_found_fixed.txt")
with open(not_found_file, "w") as f:
    for block_id in sorted(not_found):
        f.write(f"{block_id}\n")

print(f"\nĐã lưu:")
print(f"  - Block tìm thấy: {found_file}")
print(f"  - Block không tìm thấy: {not_found_file}")

# ============================================================
# TÓM TẮT
# ============================================================

print("\n" + "=" * 70)
print("TÓM TẮT")
print("=" * 70)
print(f"Tổng số core block: {n_total}")
print(f"Block tìm thấy: {n_found} ({percent:.1f}%)")
print(f"Block không tìm thấy: {len(not_found)} ({100-percent:.1f}%)")
print()
if percent >= 95:
    print("✅ Mẫu mới có ĐỦ core block → có thể định vị chính xác")
elif percent >= 80:
    print("⚠️ Mẫu mới THIẾU một số core block → định vị tương đối chính xác")
else:
    print("❌ Mẫu mới THIẾU nhiều core block → định vị kém chính xác")
