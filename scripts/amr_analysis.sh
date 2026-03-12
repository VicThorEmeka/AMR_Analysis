#!/bin/bash
set -euo pipefail

# ------------------------------------------------------------
# Configuration (adjust paths/versions if needed)
# ------------------------------------------------------------
CARD_URL="https://card.mcmaster.ca/download/0/broadstreet-v3.3.0.tar.bz2"
CARD_TAR="broadstreet-v3.3.0.tar.bz2"
CARD_DIR="card_data"                 # extraction folder
DB_NAME="reference"                  # BLAST database name
DB_DIR="databases"                   # folder for BLAST database
ARO_REF="aro_ref.tsv"                # extracted reference file
# ------------------------------------------------------------

# Check for required tools
for cmd in curl tar makeblastdb blastn awk sort join wc; do
    if ! command -v "$cmd" &>/dev/null; then
        echo "Error: $cmd not found. Please install it."
        exit 1
    fi
done

# Download and extract CARD database if not already present
if [ ! -d "$CARD_DIR" ]; then
    echo "Downloading CARD database from $CARD_URL ..."
    curl -O "$CARD_URL"
    echo "Extracting to $CARD_DIR ..."
    mkdir -p "$CARD_DIR"
    tar -xvjf "$CARD_TAR" -C "$CARD_DIR"
    # Optionally remove the tarball to save space
    # rm "$CARD_TAR"
else
    echo "CARD database already exists in $CARD_DIR"
fi

# Build BLAST database if not already built
if [ ! -f "$DB_DIR/$DB_NAME.nhr" ]; then
    echo "Building BLAST database from CARD nucleotide FASTA ..."
    mkdir -p "$DB_DIR"
    makeblastdb -in "$CARD_DIR/nucleotide_fasta_protein_homolog_model.fasta" \
                -title "$DB_NAME" -dbtype nucl -out "$DB_DIR/$DB_NAME"
else
    echo "BLAST database already exists in $DB_DIR"
fi

# Create aro_ref.tsv from aro_index.tsv (once)
if [ ! -f "$ARO_REF" ]; then
    if [ ! -f "$CARD_DIR/aro_index.tsv" ]; then
        echo "Error: $CARD_DIR/aro_index.tsv not found. Is the CARD download complete?"
        exit 1
    fi
    echo "Creating $ARO_REF from aro_index.tsv ..."
    awk -F'\t' 'BEGIN{OFS="\t"} {print $1,$8,$9,$10,$11,$12}' "$CARD_DIR/aro_index.tsv" > "$ARO_REF"
fi

# Sort the reference file once (it will be reused for all samples)
sort -k1,1 "$ARO_REF" > "aro_sorted.tsv"

# ------------------------------------------------------------
# Function to process a single FASTA file
# ------------------------------------------------------------
process_fasta() {
    local fasta=$1
    local base=$(basename "$fasta" .fasta)
    local blast_out="${base}.tsv"
    local header_out="${base}_header.tsv"
    local filtered="${base}_filtered.tsv"
    local sorted="${base}_sorted.tsv"
    local amr_out="${base}_amr.tsv"
    local final_out="${base}_final.tsv"

    echo ">>> Processing $fasta ..."

    # Run BLAST
    blastn -db "$DB_DIR/$DB_NAME" -query "$fasta" -evalue 1e-30 -word_size 11 \
           -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore" \
           > "$blast_out"

    # Add header to raw BLAST output
    awk 'BEGIN{print "qseqid\tsseqid\tpident\tlength\tmismatch\tgapopen\tqstart\tqend\tsstart\tsend\tevalue\tbitscore"}1' \
        "$blast_out" > "$header_out"

    # Filter rows with %identity >= 90, extract ARO and Gene from sseqid (CARD headers contain "|" separated fields)
    ( echo -e "ID\tARO\tGene\t%identity\talignment_length\tmismatches\tgap_opens\tq_start\tq_end\ts_start\ts_end\tevalue\tbit_score"
      awk -F'\t' -v OFS='\t' 'NR>1 && $3>=90 {
          split($2, a, "|"); 
          aro = a[5]; 
          gene = a[6]; 
          print $1, aro, gene, $3, $4, $5, $6, $7, $8, $9, $10, $11, $12
      }' "$header_out" ) > "$filtered"

    # Sort filtered file by ARO (field 2)
    sort -k2,2 "$filtered" > "$sorted"

    # Join with the pre‑sorted reference file (aro_sorted.tsv)
    join -t $'\t' -1 2 -2 1 "$sorted" "aro_sorted.tsv" > "$amr_out"

    # Summary statistics for this organism
    echo "---- AMR Genes count for $base:"
    awk -F'\t' 'NR>1 {print $3}' "$amr_out" | sort | uniq | wc -l

    echo "---- AMR Genes unique list for $base:"
    awk -F'\t' 'NR>1 {print $3}' "$amr_out" | sort | uniq

    echo "---- Drug family / Resistance class count for $base (column 16):"
    awk -F'\t' 'NR>1 {print $16}' "$amr_out" | sort | uniq -c | sort -nr

    # Final table with ID, Gene, Resistance class, Gene families
    # (columns: 2=ID? actually $2 is ARO, $3=Gene, $16=Resistance class, $18=Gene families)
    awk -F'\t' '{print $2, $3, $16, $18}' "$amr_out" > "$final_out"
    echo "---- Final table written to $final_out"
    echo ""
}

# ------------------------------------------------------------
# Main: process files from command line or use a default list
# ------------------------------------------------------------
if [ $# -eq 0 ]; then
    echo "No FASTA files provided as arguments. Using default list:"
    echo "  Escherichia_coli.fasta  Klebsiella_pneumoniae.fasta  Staphylococcus_aureus.fasta"
    for f in Escherichia_coli.fasta Klebsiella_pneumoniae.fasta Staphylococcus_aureus.fasta; do
        if [ -f "$f" ]; then
            process_fasta "$f"
        else
            echo "Warning: $f not found, skipping."
        fi
    done
else
    for f in "$@"; do
        if [ -f "$f" ]; then
            process_fasta "$f"
        else
            echo "Warning: $f not found, skipping."
        fi
    done
fi

echo "All processing completed."
