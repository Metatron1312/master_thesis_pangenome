import os
import subprocess
from Bio import SeqIO, AlignIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# ============================================================
# CẤU HÌNH
# ============================================================

# Tên mẫu mới
NEW_SAMPLE_NAME = "AB_Precipitated_Purple_20"

# Thư mục chứa sequence thô của mẫu mới (đã trích xuất)
NEW_SAMPLE_BLOCKS_DIR = "/Users/shinra/Bioinformatics/WGS_AMR/data_pasteur/phylogenetic_placement/new_sample_blocks"

# Thư mục chứa alignment tham chiếu (107 mẫu)
REFERENCE_ALIGNED_DIR = "/Users/shinra/Bioinformatics/WGS_AMR/data_public/phylogenetic/iqtree/core_genome/core_block_aligned"

# Thư mục output
OUTPUT_DIR = "/Users/shinra/Bioinformatics/WGS_AMR/data_pasteur/phylogenetic_placement"
ALIGNED_BLOCKS_DIR = os.path.join(OUTPUT_DIR, "new_sample_aligned_keeplength")
os.makedirs(ALIGNED_BLOCKS_DIR, exist_ok=True)

# Danh sách core block
CORE_BLOCKS_FILE = "/Users/shinra/Bioinformatics/WGS_AMR/data_public/phylogenetic/iqtree/core_genome/core_blocks.txt"

# Docker image MAFFT
MAFFT_IMAGE = "staphb/mafft:latest"

# ============================================================
# BƯỚC 1: ĐỌC DANH SÁCH CORE BLOCK
# ============================================================

print("=" * 70)
print("ALIGN ĐẦY ĐỦ 691 BLOCK (MAFFT --add --keeplength)")
print("=" * 70)

print("\nBƯỚC 1: ĐỌC DANH SÁCH CORE BLOCK")
print("-" * 70)

with open(CORE_BLOCKS_FILE) as f:
    core_blocks = [line.strip() for line in f if line.strip()]

print(f"Số core block: {len(core_blocks)}")
print(f"Tên mẫu mới: {NEW_SAMPLE_NAME}")

# ============================================================
# BƯỚC 2: TẠO THƯ MỤC TẠM
# ============================================================

TEMP_DIR = os.path.join(OUTPUT_DIR, "temp_align_keeplength_full")
os.makedirs(TEMP_DIR, exist_ok=True)

# ============================================================
# BƯỚC 3: ALIGN TỪNG BLOCK
# ============================================================

print("\nBƯỚC 2: ALIGN TỪNG BLOCK")
print("-" * 70)

success = 0
failed = 0
skipped = 0
length_changes = []

for i, block_id in enumerate(core_blocks):
    # File sequence thô của mẫu mới
    new_sample_file = os.path.join(NEW_SAMPLE_BLOCKS_DIR, f"block_{block_id}.fa")
    
    # File alignment tham chiếu
    ref_aligned_file = os.path.join(REFERENCE_ALIGNED_DIR, f"block_{block_id}.aln.fa")
    
    if not os.path.exists(new_sample_file) or not os.path.exists(ref_aligned_file):
        skipped += 1
        continue
    
    # Đọc alignment tham chiếu
    ref_alignment = AlignIO.read(ref_aligned_file, "fasta")
    ref_length = ref_alignment.get_alignment_length()
    
    # Đọc sequence thô của mẫu mới
    new_records = list(SeqIO.parse(new_sample_file, "fasta"))
    if len(new_records) == 0:
        skipped += 1
        continue
    
    new_seq = str(new_records[0].seq)
    
    # Tạo file query
    query_file = os.path.join(TEMP_DIR, f"query_{block_id}.fa")
    with open(query_file, "w") as f:
        f.write(f">{NEW_SAMPLE_NAME}\n{new_seq}\n")
    
    # Output file
    output_file = os.path.join(ALIGNED_BLOCKS_DIR, f"block_{block_id}.aln.fa")
    
    try:
        # Chạy MAFFT --add --keeplength
        subprocess.run([
            "docker", "run", "--rm",
            "-v", f"{TEMP_DIR}:/data/input:ro",
            "-v", f"{REFERENCE_ALIGNED_DIR}:/data/ref:ro",
            "-v", f"{ALIGNED_BLOCKS_DIR}:/data/output",
            MAFFT_IMAGE,
            "mafft", "--add", f"/data/input/query_{block_id}.fa",
            "--keeplength", "--quiet", "--reorder",
            f"/data/ref/block_{block_id}.aln.fa"
        ], stdout=open(output_file, "w"), stderr=subprocess.DEVNULL, check=True)
        
        # Kiểm tra độ dài
        new_alignment = AlignIO.read(output_file, "fasta")
        new_length = new_alignment.get_alignment_length()
        
        if new_length != ref_length:
            length_changes.append((block_id, ref_length, new_length, new_length - ref_length))
        
        success += 1
    except Exception as e:
        print(f"  LỖI block {block_id}: {e}")
        failed += 1
    
    # Xóa file tạm
    if os.path.exists(query_file):
        os.remove(query_file)
    
    if (i + 1) % 50 == 0:
        print(f"  Đã xử lý {i + 1}/{len(core_blocks)} block")

# ============================================================
# BƯỚC 4: KẾT QUẢ
# ============================================================

print(f"\nKết quả:")
print(f"  Thành công: {success}")
print(f"  Thất bại: {failed}")
print(f"  Bỏ qua: {skipped}")
print(f"  Số block bị thay đổi độ dài: {len(length_changes)}")

if length_changes:
    print(f"\n  Chi tiết các block bị thay đổi độ dài:")
    for block_id, ref_len, new_len, diff in length_changes[:20]:
        print(f"    Block {block_id}: ref={ref_len}, new={new_len}, diff={diff:+d}")
    
    if len(length_changes) > 20:
        print(f"    ... và {len(length_changes) - 20} block khác")

# ============================================================
# BƯỚC 5: TÓM TẮT
# ============================================================

print("\n" + "=" * 70)
print("TÓM TẮT")
print("=" * 70)
print(f"Thư mục output: {ALIGNED_BLOCKS_DIR}")
print(f"Số file aligned: {len([f for f in os.listdir(ALIGNED_BLOCKS_DIR) if f.endswith('.aln.fa')])}")

# Tính tổng số cột
total_new_columns = 0
for block_id in core_blocks:
    output_file = os.path.join(ALIGNED_BLOCKS_DIR, f"block_{block_id}.aln.fa")
    if os.path.exists(output_file):
        try:
            alignment = AlignIO.read(output_file, "fasta")
            total_new_columns += alignment.get_alignment_length()
        except:
            pass

print(f"Tổng số cột của new sample: {total_new_columns:,}")
