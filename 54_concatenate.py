import os
from Bio import SeqIO, AlignIO
from collections import OrderedDict

# ============================================================
# CẤU HÌNH
# ============================================================

# Thư mục chứa alignment của mẫu mới (đã align với keeplength)
ALIGNED_BLOCKS_DIR = "/Users/shinra/Bioinformatics/WGS_AMR/data_pasteur/phylogenetic_placement/new_sample_aligned_keeplength"

# Danh sách core block
CORE_BLOCKS_FILE = "/Users/shinra/Bioinformatics/WGS_AMR/data_public/phylogenetic/iqtree/core_genome/core_blocks.txt"

# Output
OUTPUT_DIR = "/Users/shinra/Bioinformatics/WGS_AMR/data_pasteur/phylogenetic_placement"
OUTPUT_FASTA = os.path.join(OUTPUT_DIR, "core_genome_aln_with_new_sample_keeplength.fa")

# ============================================================
# BƯỚC 1: ĐỌC DANH SÁCH CORE BLOCK
# ============================================================

print("=" * 70)
print("CONCATENATE 691 BLOCK (108 MẪU)")
print("=" * 70)

print("\nBƯỚC 1: ĐỌC DANH SÁCH CORE BLOCK")
print("-" * 70)

with open(CORE_BLOCKS_FILE) as f:
    core_blocks = [line.strip() for line in f if line.strip()]

print(f"Số core block: {len(core_blocks)}")

# ============================================================
# BƯỚC 2: NỐI CÁC ALIGNMENT LẠI
# ============================================================

print("\nBƯỚC 2: NỐI CÁC ALIGNMENT LẠI")
print("-" * 70)

# Dictionary: sample_id -> concatenated sequence
concatenated = OrderedDict()

# Biến đếm
total_columns = 0
blocks_processed = 0
blocks_failed = 0

for i, block_id in enumerate(core_blocks):
    aligned_file = os.path.join(ALIGNED_BLOCKS_DIR, f"block_{block_id}.aln.fa")
    
    if not os.path.exists(aligned_file):
        print(f"  CẢNH BÁO: Không tìm thấy {aligned_file}")
        blocks_failed += 1
        continue
    
    # Đọc alignment
    alignment = AlignIO.read(aligned_file, "fasta")
    
    if len(alignment) == 0:
        print(f"  CẢNH BÁO: File rỗng {aligned_file}")
        blocks_failed += 1
        continue
    
    # Kiểm tra tất cả sequence có cùng độ dài không
    lengths = [len(record.seq) for record in alignment]
    if len(set(lengths)) != 1:
        print(f"  CẢNH BÁO: Block {block_id} có độ dài KHÔNG ĐỀU: {set(lengths)}")
        blocks_failed += 1
        continue
    
    block_length = lengths[0]
    total_columns += block_length
    blocks_processed += 1
    
    # Thêm sequence vào concatenated
    for record in alignment:
        sample_id = record.id
        if sample_id not in concatenated:
            concatenated[sample_id] = ""
        concatenated[sample_id] += str(record.seq)
    
    if (i + 1) % 50 == 0:
        print(f"  Đã xử lý {i + 1}/{len(core_blocks)} block")

print(f"\nHoàn tất nối alignment!")
print(f"  Số block xử lý: {blocks_processed}")
print(f"  Số block thất bại: {blocks_failed}")
print(f"  Tổng số cột: {total_columns:,}")
print(f"  Số mẫu: {len(concatenated)}")

# ============================================================
# BƯỚC 3: KIỂM TRA ĐỘ DÀI
# ============================================================

print("\nBƯỚC 3: KIỂM TRA ĐỘ DÀI")
print("-" * 70)

lengths = [len(seq) for seq in concatenated.values()]
if len(set(lengths)) != 1:
    print(f"⚠️  CẢNH BÁO: Các sequence có độ dài KHÁC NHAU!")
    print(f"  Độ dài: {set(lengths)}")
else:
    print(f"✅ Tất cả sequence có cùng độ dài: {lengths[0]:,} cột")

# ============================================================
# BƯỚC 4: LƯU FILE ALIGNMENT
# ============================================================

print("\nBƯỚC 4: LƯU FILE ALIGNMENT")
print("-" * 70)

with open(OUTPUT_FASTA, "w") as f:
    for sample_id, seq in concatenated.items():
        f.write(f">{sample_id}\n")
        for i in range(0, len(seq), 80):
            f.write(seq[i:i+80] + "\n")

print(f"Đã lưu: {OUTPUT_FASTA}")
print(f"Kích thước: {os.path.getsize(OUTPUT_FASTA) / 1024 / 1024:.2f} MB")
print(f"Số mẫu: {len(concatenated)}")
print(f"Số cột: {lengths[0] if len(set(lengths)) == 1 else 'KHÔNG ĐỀU'}")

# ============================================================
# BƯỚC 5: KIỂM TRA MẪU MỚI
# ============================================================

print("\nBƯỚC 5: KIỂM TRA MẪU MỚI")
print("-" * 70)

# Tìm mẫu mới (khác với 107 mẫu cũ)
# Đọc 107 mẫu cũ từ reference
old_samples = set()
ref_file = "/Users/shinra/Bioinformatics/WGS_AMR/data_public/phylogenetic/iqtree/core_genome/core_genome_aln.fa"
if os.path.exists(ref_file):
    for record in SeqIO.parse(ref_file, "fasta"):
        old_samples.add(record.id)

# Tìm mẫu mới
new_samples = set(concatenated.keys()) - old_samples

if new_samples:
    print(f"✅ Mẫu mới tìm thấy: {new_samples}")
    for sample_id in new_samples:
        print(f"  Độ dài: {len(concatenated[sample_id]):,} cột")
else:
    print(f"❌ Không tìm thấy mẫu mới")

# ============================================================
# TÓM TẮT
# ============================================================

print("\n" + "=" * 70)
print("TÓM TẮT")
print("=" * 70)
print(f"File output: {OUTPUT_FASTA}")
print(f"Số mẫu: {len(concatenated)}")
print(f"Số cột: {lengths[0] if len(set(lengths)) == 1 else 'KHÔNG ĐỀU'}")
print(f"Kích thước: {os.path.getsize(OUTPUT_FASTA) / 1024 / 1024:.2f} MB")
print(f"Mẫu mới: {new_samples}")
