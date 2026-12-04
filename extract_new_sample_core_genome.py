import os
import json
import subprocess
from Bio import SeqIO
from Bio.Seq import Seq
from collections import defaultdict

# ============================================================
# CẤU HÌNH
# ============================================================

NEW_SAMPLE_FASTA = "/Users/shinra/Bioinformatics/WGS_AMR/data_pasteur/combined_contigs/AB_Precipitated_Purple_20.final.complete.fasta"
GRAPH_JSON = "/Users/shinra/Bioinformatics/WGS_AMR/data_public/pangraph_106_samples_with_refseq/graph_and_stats/pangenome_106_strains_with_refseq.json"
CORE_BLOCKS_FILE = "/Users/shinra/Bioinformatics/WGS_AMR/data_public/phylogenetic/iqtree/core_genome/core_blocks.txt"
OUTPUT_DIR = "/Users/shinra/Bioinformatics/WGS_AMR/data_pasteur/phylogenetic_placement"
os.makedirs(OUTPUT_DIR, exist_ok=True)

BLOCKS_SEQ_DIR = os.path.join(OUTPUT_DIR, "new_sample_blocks")
os.makedirs(BLOCKS_SEQ_DIR, exist_ok=True)

# ============================================================
# BƯỚC 1: ĐỌC CORE BLOCK
# ============================================================

print("=" * 70)
print("BƯỚC 1: ĐỌC CORE BLOCK")
print("=" * 70)

with open(CORE_BLOCKS_FILE) as f:
    core_blocks = [line.strip() for line in f if line.strip()]

print(f"Số core block: {len(core_blocks)}")

# ============================================================
# BƯỚC 2: TRÍCH XUẤT CONSENSUS
# ============================================================

print("\n" + "=" * 70)
print("BƯỚC 2: TRÍCH XUẤT CONSENSUS")
print("=" * 70)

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
# BƯỚC 3: CHẠY BLAST
# ============================================================

print("\n" + "=" * 70)
print("BƯỚC 3: CHẠY BLAST")
print("=" * 70)

blast_output = os.path.join(OUTPUT_DIR, "blast_results_fixed.tsv")

if not os.path.exists(blast_output):
    subprocess.run([
        "blastn",
        "-query", consensus_file,
        "-subject", NEW_SAMPLE_FASTA,
        "-out", blast_output,
        "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore",
        "-evalue", "1e-10",
        "-max_target_seqs", "100"
    ], check=True)
    print(f"Đã chạy BLAST: {blast_output}")
else:
    print(f"File BLAST đã tồn tại: {blast_output}")

# ============================================================
# BƯỚC 4: ĐỌC MẪU MỚI
# ============================================================

print("\n" + "=" * 70)
print("BƯỚC 4: ĐỌC MẪU MỚI")
print("=" * 70)

new_sample_seqs = {}
for record in SeqIO.parse(NEW_SAMPLE_FASTA, "fasta"):
    new_sample_seqs[record.id] = str(record.seq)

print(f"Số contig của mẫu mới: {len(new_sample_seqs)}")

# ============================================================
# BƯỚC 5: ĐỌC KẾT QUẢ BLAST
# ============================================================

print("\n" + "=" * 70)
print("BƯỚC 5: ĐỌC KẾT QUẢ BLAST")
print("=" * 70)

block_hits = defaultdict(list)
with open(blast_output) as f:
    for line in f:
        parts = line.strip().split('\t')
        if len(parts) < 12:
            continue
        
        qseqid = parts[0]  # block ID
        sseqid = parts[1]  # contig của mẫu mới
        pident = float(parts[2])
        length = int(parts[3])
        qstart = int(parts[6])
        qend = int(parts[7])
        sstart = int(parts[8])
        send = int(parts[9])
        bitscore = float(parts[11])
        
        if pident >= 80:
            block_hits[qseqid].append({
                'sseqid': sseqid,
                'pident': pident,
                'length': length,
                'qstart': qstart,
                'qend': qend,
                'sstart': sstart,
                'send': send,
                'bitscore': bitscore,
            })

print(f"Số block có hit: {len(block_hits)}")

# ============================================================
# BƯỚC 6: TRÍCH XUẤT SEQUENCE
# ============================================================

print("\n" + "=" * 70)
print("BƯỚC 6: TRÍCH XUẤT SEQUENCE")
print("=" * 70)

extracted = 0

for block_id in core_blocks:
    if block_id not in block_hits:
        continue
    
    # Lấy hit có bitscore cao nhất
    best_hit = max(block_hits[block_id], key=lambda x: x['bitscore'])
    
    contig_id = best_hit['sseqid']
    if contig_id not in new_sample_seqs:
        continue
    
    contig_seq = new_sample_seqs[contig_id]
    
    # Lấy sequence từ tọa độ BLAST
    sstart = min(best_hit['sstart'], best_hit['send'])
    send = max(best_hit['sstart'], best_hit['send'])
    
    # Chuyển về 0-based
    block_seq = contig_seq[sstart-1:send]
    
    # Nếu strand là âm, lấy reverse complement
    if best_hit['sstart'] > best_hit['send']:
        block_seq = str(Seq(block_seq).reverse_complement())
    
    # Lưu
    output_file = os.path.join(BLOCKS_SEQ_DIR, f"block_{block_id}.fa")
    with open(output_file, "w") as f:
        f.write(f">{block_id}\n{block_seq}\n")
    
    extracted += 1

print(f"Đã trích xuất {extracted} block")
print(f"Thư mục output: {BLOCKS_SEQ_DIR}")

# ============================================================
# TÓM TẮT
# ============================================================

print("\n" + "=" * 70)
print("TÓM TẮT")
print("=" * 70)
print(f"Số core block: {len(core_blocks)}")
print(f"Số block có hit: {len(block_hits)}")
print(f"Số block đã trích xuất: {extracted}")
print(f"Thư mục output: {BLOCKS_SEQ_DIR}")
