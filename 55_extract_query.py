import os
from Bio import SeqIO

# ============================================================
# CẤU HÌNH
# ============================================================

# File alignment 108 mẫu (đã tạo từ concatenate)
INPUT_FASTA = "/Users/shinra/Bioinformatics/WGS_AMR/data_pasteur/phylogenetic_placement/core_genome_aln_with_new_sample_keeplength.fa"

# Tên mẫu mới cần tách
QUERY_NAME = "AB_Precipitated_Purple_20"

# File output cho query
OUTPUT_QUERY = "/Users/shinra/Bioinformatics/WGS_AMR/data_pasteur/phylogenetic_placement/query_keeplength.fa"

# ============================================================
# BƯỚC 1: KIỂM TRA INPUT
# ============================================================

print("=" * 70)
print("TÁCH QUERY TỪ ALIGNMENT 108 MẪU (KEEPLENGTH)")
print("=" * 70)

print("\nBƯỚC 1: KIỂM TRA INPUT")
print("-" * 70)

if not os.path.exists(INPUT_FASTA):
    print(f"❌ File không tồn tại: {INPUT_FASTA}")
    exit(1)

print(f"File input: {INPUT_FASTA}")
print(f"Kích thước: {os.path.getsize(INPUT_FASTA) / 1024 / 1024:.2f} MB")

# ============================================================
# BƯỚC 2: ĐẾM SỐ MẪU VÀ SỐ CỘT
# ============================================================

print("\nBƯỚC 2: KIỂM TRA ALIGNMENT")
print("-" * 70)

n_samples = 0
n_columns = None

for record in SeqIO.parse(INPUT_FASTA, "fasta"):
    n_samples += 1
    if n_columns is None:
        n_columns = len(record.seq)

print(f"Số mẫu: {n_samples}")
print(f"Số cột: {n_columns:,}")

# ============================================================
# BƯỚC 3: TÁCH QUERY
# ============================================================

print("\nBƯỚC 3: TÁCH QUERY")
print("-" * 70)

found = False

with open(OUTPUT_QUERY, "w") as out:
    for record in SeqIO.parse(INPUT_FASTA, "fasta"):
        if record.id == QUERY_NAME:
            out.write(f">{record.id}\n{record.seq}\n")
            print(f"✅ Đã tách mẫu: {record.id}")
            print(f"   Độ dài: {len(record.seq):,} cột")
            found = True
            break

if not found:
    print(f"❌ Không tìm thấy mẫu '{QUERY_NAME}' trong alignment")
    print(f"   Các mẫu có trong alignment (10 đầu tiên):")
    for i, record in enumerate(SeqIO.parse(INPUT_FASTA, "fasta")):
        if i >= 10:
            break
        print(f"     - {record.id}")
    exit(1)

# ============================================================
# BƯỚC 4: KIỂM TRA OUTPUT
# ============================================================

print("\nBƯỚC 4: KIỂM TRA OUTPUT")
print("-" * 70)

if os.path.exists(OUTPUT_QUERY):
    print(f"✅ File query đã tạo: {OUTPUT_QUERY}")
    print(f"   Kích thước: {os.path.getsize(OUTPUT_QUERY):,} bytes")
    
    # Đọc lại để kiểm tra
    with open(OUTPUT_QUERY) as f:
        for record in SeqIO.parse(f, "fasta"):
            print(f"   Tên mẫu: {record.id}")
            print(f"   Độ dài: {len(record.seq):,} cột")
            print(f"   100 ký tự đầu: {str(record.seq)[:100]}")
            break

# ============================================================
# TÓM TẮT
# ============================================================

print("\n" + "=" * 70)
print("TÓM TẮT")
print("=" * 70)
print(f"File input: {INPUT_FASTA}")
print(f"File query: {OUTPUT_QUERY}")
print(f"Số mẫu trong alignment gốc: {n_samples}")
print(f"Số cột: {n_columns:,}")
print(f"Query: {QUERY_NAME}")
