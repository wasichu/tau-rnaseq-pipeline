#!/bin/bash
# setup_references.sh - Download and prepare GENCODE reference files
# Run from project root: ./scripts/setup_references.sh

set -e  # Exit on error

# Ensure we're in project root
cd "$(dirname "$0")/.."

echo "==================================="
echo "GENCODE Reference Setup"
echo "==================================="

echo "Creating reference directory..."
mkdir -p reference

echo ""
echo "Downloading GENCODE v49 transcriptome (~52 MB)..."
wget -nc -P reference/ \
  https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.transcripts.fa.gz \
  || echo "File already exists, skipping download."

echo ""
echo "Downloading GENCODE v49 annotation (~50 MB compressed)..."
wget -nc -P reference/ \
  https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.primary_assembly.annotation.gtf.gz \
  || echo "File already exists, skipping download."

echo ""
echo "Decompressing GTF annotation..."
if [ -f reference/gencode.v49.primary_assembly.annotation.gtf ]; then
    echo "GTF already decompressed, skipping."
else
    gunzip -k reference/gencode.v49.primary_assembly.annotation.gtf.gz
fi

echo ""
echo "Building Salmon index (this will take 10-15 minutes)..."
if [ -d reference/salmon_index_v49 ]; then
    echo "Salmon index already exists, skipping build."
else
    pixi run salmon index \
      -t reference/gencode.v49.transcripts.fa.gz \
      -i reference/salmon_index_v49 \
      --gencode \
      -k 31
fi

echo ""
echo "==================================="
echo "Setup complete!"
echo "==================================="
echo "Reference files ready in: reference/"
echo ""
echo "Contents:"
ls -lh reference/
echo ""
echo "Next steps:"
echo "1. Download SRA data: ./scripts/download_SRRs.sh"
echo "2. Or run pipeline with existing data"
