#!/bin/bash
#SBATCH -p highmem
#SBATCH --job-name=mixcr_imgt
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=endikaprieto@vhio.net
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=100gb
#SBATCH --time=72:00:00
#SBATCH --output=%x_%j.log
#SBATCH --error=%x_%j.err
set -euo pipefail
# configuration
# MiXCR license: export MI_LICENSE before sbatch (never write it in the script)
LICENSE="${MI_LICENSE:?export MI_LICENSE before sbatch}"
IMAGE="ghcr.io/milaboratory/mixcr/mixcr:4.7.0-235-develop"
WORK_DIR="/mnt/bioinfnas/immuno/eprieto/tools/mixcr/ivs-tcr/R1/AGZ_GEX"
LIB_DIR="${WORK_DIR}/libraries"
LIB_NAME="imgt_hsa_tr_latest"
IMGT_ZIP_URL="https://www.imgt.org/download/V-QUEST/IMGT_V-QUEST_reference_directory.zip"
SAMPLES="Sample1 Sample2 Sample3 Sample4"
DONORS="HD11 HD05"

samples_for_donor() {
    case "$1" in
        HD11) echo "Sample1 Sample2" ;;
        HD05) echo "Sample3 Sample4" ;;
        *)
            echo "ERROR: Unknown donor: $1" >&2
            return 1
            ;;
    esac
}
SKIP_ALIGN="${1:---no-skip}"
VALIDATE_ONLY="${2:---no-validate-only}"
# functions
log_section() {
    echo ""
    echo "============================================================================="
    echo "$1"
    echo "============================================================================="
}
run_mixcr() {
    docker run --rm \
      -e MI_LICENSE="${LICENSE}" \
      -v "${LIB_DIR}":/root/.mixcr/libraries:rw \
      -v "${WORK_DIR}":/work \
      "${IMAGE}" \
      mixcr "$@"
}
build_imgt_library() {
    if [ -s "${LIB_DIR}/${LIB_NAME}.json.gz" ]; then
        echo "Existing MiXCR IMGT library found: ${LIB_DIR}/${LIB_NAME}.json.gz"
        return 0
    fi
    log_section "STEP 0: DOWNLOAD IMGT/V-QUEST REFERENCES AND BUILD MIXCR LIBRARY"
    mkdir -p "${WORK_DIR}/imgt_ref/raw" "${WORK_DIR}/imgt_ref/prepared" "${LIB_DIR}" "${WORK_DIR}/validation"
    curl -fsSL "${IMGT_ZIP_URL}" -o "${WORK_DIR}/imgt_ref/IMGT_V-QUEST_reference_directory.zip"
    rm -rf "${WORK_DIR}/imgt_ref/raw/IMGT_V-QUEST_reference_directory"
    unzip -q -o "${WORK_DIR}/imgt_ref/IMGT_V-QUEST_reference_directory.zip" -d "${WORK_DIR}/imgt_ref/raw"
    RAW_TR_DIR="$(find "${WORK_DIR}/imgt_ref/raw" -type d -path "*/Homo_sapiens/TR" | head -n 1)"
    if [ -z "${RAW_TR_DIR}" ]; then
        echo "ERROR: Could not find Homo_sapiens/TR inside IMGT ZIP"
        exit 1
    fi
    python3 - "${RAW_TR_DIR}" "${WORK_DIR}/imgt_ref/prepared" <<'PY'
import re
import sys
from pathlib import Path
raw = Path(sys.argv[1])
out = Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
wanted = ["TRAV", "TRAJ", "TRBV", "TRBD", "TRBJ"]
functional_values = {"F", "(F)", "[F]"}
def iter_fasta(path):
    header = None
    seq = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq)
                header = line[1:]
                seq = []
            else:
                seq.append(line)
        if header is not None:
            yield header, "".join(seq)
for stem in wanted:
    inp = raw / f"{stem}.fasta"
    outp = out / f"{stem}.fasta"
    if not inp.exists():
        raise SystemExit(f"Missing expected IMGT file: {inp}")
    n_in = 0
    n_out = 0
    seen = set()
    with open(outp, "w") as wh:
        for header, seq in iter_fasta(inp):
            n_in += 1
            fields = header.split("|")
            if len(fields) < 5:
                raise SystemExit(f"Unexpected IMGT header in {inp}: {header}")
            gene = fields[1].strip()
            func = fields[3].strip()
            partial = any("partial" in x.lower() for x in fields)
            if func not in functional_values:
                continue
            if partial:
                continue
            seq = re.sub(r"[\s\.\-]", "", seq).upper().replace("U", "T")
            bad = re.sub(r"[ACGT]", "", seq)
            if bad:
                raise SystemExit(f"Unexpected nucleotide(s) in {gene} from {inp}: {sorted(set(bad))}")
            if not seq or gene in seen:
                continue
            seen.add(gene)
            wh.write(f">{gene}\n")
            for i in range(0, len(seq), 80):
                wh.write(seq[i:i+80] + "\n")
            n_out += 1
    print(f"{stem}: wrote {n_out}/{n_in} functional non-partial records -> {outp}")
PY
    run_mixcr buildLibrary \
      --debug \
      --force-overwrite \
      --species hsa \
      --taxon-id 9606 \
      --chain TRA \
      --v-genes-from-fasta /work/imgt_ref/prepared/TRAV.fasta \
      --v-gene-feature VRegion \
      --j-genes-from-fasta /work/imgt_ref/prepared/TRAJ.fasta \
      --j-gene-feature JRegion \
      /root/.mixcr/libraries/${LIB_NAME}.TRA.json.gz \
      > "${WORK_DIR}/validation/${LIB_NAME}.TRA.buildLibrary.log" 2>&1
    run_mixcr buildLibrary \
      --debug \
      --force-overwrite \
      --species hsa \
      --taxon-id 9606 \
      --chain TRB \
      --v-genes-from-fasta /work/imgt_ref/prepared/TRBV.fasta \
      --v-gene-feature VRegion \
      --d-genes-from-fasta /work/imgt_ref/prepared/TRBD.fasta \
      --d-gene-feature DRegion \
      --j-genes-from-fasta /work/imgt_ref/prepared/TRBJ.fasta \
      --j-gene-feature JRegion \
      /root/.mixcr/libraries/${LIB_NAME}.TRB.json.gz \
      > "${WORK_DIR}/validation/${LIB_NAME}.TRB.buildLibrary.log" 2>&1
    run_mixcr mergeLibrary \
      --force-overwrite \
      /root/.mixcr/libraries/${LIB_NAME}.TRA.json.gz \
      /root/.mixcr/libraries/${LIB_NAME}.TRB.json.gz \
      /root/.mixcr/libraries/${LIB_NAME}.json.gz
    run_mixcr debugLibrary \
      /root/.mixcr/libraries/${LIB_NAME}.json.gz \
      > "${WORK_DIR}/validation/${LIB_NAME}.debugLibrary.txt" 2>&1
    echo "Built library: ${LIB_DIR}/${LIB_NAME}.json.gz"
    echo "Debug report: ${WORK_DIR}/validation/${LIB_NAME}.debugLibrary.txt"
}
# workflow
mkdir -p "${WORK_DIR}/imgt" "${WORK_DIR}/samples" "${WORK_DIR}/validation" "${LIB_DIR}"
build_imgt_library
if [ "$VALIDATE_ONLY" == "--validate-only" ]; then
    log_section "VALIDATION ONLY MODE"
    echo "Skipping MixCR pipeline after library build/debug validation."
    exit 0
fi
if [ "$SKIP_ALIGN" != "--skip-align" ]; then
    log_section "STEP 1: ALIGN with custom IMGT/V-QUEST-derived library"
    run_mixcr align \
      --force-overwrite \
      --library "${LIB_NAME}" \
      --preset 10x-sc-xcr-vdj-gemx-v3 \
      --species hsa \
      --report /work/imgt/imgt_result.align.report.txt \
      --json-report /work/imgt/imgt_result.align.report.json \
      --save-output-file-names /work/imgt/imgt_result.align.list.tsv \
      --sample-sheet /work/10x-sample-sheet.tsv \
      /work/samples/sample_result.consensus.4.mic \
      /work/imgt/imgt_result.alignments.vdjca
    echo "✓ Alignment complete"
    log_section "STEPS 2-6: PER-SAMPLE PROCESSING (refine → extend → assemble → assembleContigs → assembleCells)"
    for SAMPLE in ${SAMPLES}; do
      echo ""
      echo "--- Processing ${SAMPLE} ---"
      run_mixcr refineTagsAndSort \
        --force-overwrite \
        --report /work/imgt/imgt_result.${SAMPLE}.refine.report.txt \
        --json-report /work/imgt/imgt_result.${SAMPLE}.refine.report.json \
        /work/imgt/imgt_result.${SAMPLE}.alignments.vdjca \
        /work/imgt/imgt_result.${SAMPLE}.refined.vdjca
      run_mixcr extend \
        --force-overwrite \
        --report /work/imgt/imgt_result.${SAMPLE}.extend.report.txt \
        --json-report /work/imgt/imgt_result.${SAMPLE}.extend.report.json \
        /work/imgt/imgt_result.${SAMPLE}.refined.vdjca \
        /work/imgt/imgt_result.${SAMPLE}.extended.vdjca
      run_mixcr assemble \
        --force-overwrite \
        --report /work/imgt/imgt_result.${SAMPLE}.assemble.report.txt \
        --json-report /work/imgt/imgt_result.${SAMPLE}.assemble.report.json \
        /work/imgt/imgt_result.${SAMPLE}.extended.vdjca \
        /work/imgt/imgt_result.${SAMPLE}.clna
      run_mixcr assembleContigs \
        --force-overwrite \
        --report /work/imgt/imgt_result.${SAMPLE}.assembleContigs.report.txt \
        --json-report /work/imgt/imgt_result.${SAMPLE}.assembleContigs.report.json \
        /work/imgt/imgt_result.${SAMPLE}.clna \
        /work/imgt/imgt_result.${SAMPLE}.contigs.clns
      run_mixcr assembleCells \
        --force-overwrite \
        --report /work/imgt/imgt_result.${SAMPLE}.assembleCells.report.txt \
        --json-report /work/imgt/imgt_result.${SAMPLE}.assembleCells.report.json \
        /work/imgt/imgt_result.${SAMPLE}.contigs.clns \
        /work/imgt/imgt_result.${SAMPLE}.assembledCells.clns
      echo "✓ ${SAMPLE} complete"
    done
    echo "✓ All samples processed"
fi


# STEP 7: findAlleles per donor (do not pool unrelated donors)
log_section "STEP 7: FIND ALLELES with MixCR PER DONOR"

for DONOR in ${DONORS}; do
  echo ""
  echo "--- Finding alleles for ${DONOR}: $(samples_for_donor "${DONOR}") ---"

  INPUT_CLNS=()
  for SAMPLE in $(samples_for_donor "${DONOR}"); do
    INPUT_CLNS+=("/work/imgt/imgt_result.${SAMPLE}.contigs.clns")
  done

  docker run --rm \
    -e MI_LICENSE="${LICENSE}" \
    -v "${LIB_DIR}":/root/.mixcr/libraries:ro \
    -v "${WORK_DIR}":/work \
    "${IMAGE}" \
    mixcr findAlleles \
      --force-overwrite \
      --output-template '/work/imgt/{file_name}_alleles.clns' \
      --export-alleles-mutations "/work/imgt/imgt_result.${DONOR}.alleles_stats.tsv" \
      "${INPUT_CLNS[@]}"

  echo "✓ MixCR findAlleles complete for ${DONOR}"
done

# STEP 8: exportClones (for all samples)
log_section "STEP 8: EXPORT CLONES"

for SAMPLE in ${SAMPLES}; do
  echo "Exporting ${SAMPLE}..."
  docker run --rm \
    -e MI_LICENSE="${LICENSE}" \
    -v "${LIB_DIR}":/root/.mixcr/libraries:ro \
    -v "${WORK_DIR}":/work \
    "${IMAGE}" \
    mixcr exportClones \
      --force-overwrite \
      --drop-default-fields \
      --dont-split-files \
      --split-by-tags Cell \
      -tags Cell \
      -cellId \
      -cellGroup \
      -cloneId \
      -chains \
      -topChains \
      -readCount \
      -uniqueTagCount Molecule \
      -vHit \
      -dHit \
      -jHit \
      -cHit \
      -vHitsWithScore \
      -dHitsWithScore \
      -jHitsWithScore \
      -cHitsWithScore \
      -vBestIdentityPercent \
      -dBestIdentityPercent \
      -jBestIdentityPercent \
      -cBestIdentityPercent \
      -nFeature CDR3 \
      -aaFeature CDR3 \
      /work/imgt/imgt_result.${SAMPLE}.contigs_alleles.clns \
      /work/imgt/imgt_result.${SAMPLE}.cell_alleles.tsv
done

echo "✓ Export complete"

# validation
log_section "STEP 9-11: CREDIBILITY VALIDATION AND FILTERING"

python3 << 'VALIDATION_SCRIPT'
import csv
from collections import defaultdict
import os
import re

work_dir = "/mnt/bioinfnas/immuno/eprieto/tools/mixcr/ivs-tcr/R1/AGZ_GEX"
base_analysis_dir = f"{work_dir}/validation"
os.makedirs(base_analysis_dir, exist_ok=True)

donor_samples = {
    'HD11': ['Sample1', 'Sample2'],
    'HD05': ['Sample3', 'Sample4'],
}

# Segment-aware validation.
# findAlleles is used for V/D/J allele support when present in alleles_stats.tsv.
# Constant-region C alleles/suballeles are not expected to be represented reliably
# in alleles_stats.tsv, so TRAC/TRBC suballeles are summarized separately from
# bestCHit/allCHitsWithScore exported clone/cell assignments.
segment_hit_fields = {
    'V': ['bestVHit', 'allVHitsWithScore'],
    'D': ['bestDHit', 'allDHitsWithScore'],
    'J': ['bestJHit', 'allJHitsWithScore'],
    'C': ['bestCHit', 'allCHitsWithScore'],
}

best_hit_fields = {
    'V': ['bestVHit'],
    'D': ['bestDHit'],
    'J': ['bestJHit'],
    'C': ['bestCHit'],
}

all_hit_fields = {
    'V': ['allVHitsWithScore'],
    'D': ['allDHitsWithScore'],
    'J': ['allJHitsWithScore'],
    'C': ['allCHitsWithScore'],
}

tcr_gene_prefix_to_segment = {
    'TRAV': 'V', 'TRBV': 'V', 'TRDV': 'V', 'TRGV': 'V',
    'TRBD': 'D', 'TRDD': 'D',
    'TRAJ': 'J', 'TRBJ': 'J', 'TRDJ': 'J', 'TRGJ': 'J',
    'TRAC': 'C', 'TRBC': 'C', 'TRDC': 'C', 'TRGC': 'C',
}

missing_values = {'', '-', '.', 'NA', 'N/A', 'NaN', 'nan', 'None', 'null'}
removed_status = 'REMOVED_BECAUSE_NOT_REPRESENTED_IN_SOURCE_FILES'


def safe_int(value, default=0):
    try:
        if value is None:
            return default
        return int(float(str(value).strip()))
    except (TypeError, ValueError):
        return default


def classify_gene_segment(gene_name):
    gene_name = (gene_name or '').strip()
    for prefix, segment in tcr_gene_prefix_to_segment.items():
        if gene_name.startswith(prefix):
            return segment
    return 'OTHER'


def strip_hit_annotations(hit):
    hit = (hit or '').strip()
    if hit in missing_values:
        return ''

    # Remove MixCR score/identity annotations, e.g. TRBC1*01(123.4), keeping the allele.
    hit = re.split(r'\s*\(', hit, maxsplit=1)[0].strip()
    hit = hit.split()[0].strip()

    # Remove rare key=value wrappers if they appear in exported compound fields.
    if '=' in hit:
        hit = hit.split('=', 1)[-1].strip()

    return '' if hit in missing_values else hit


def clean_hit_to_allele(hit):
    return strip_hit_annotations(hit)


def clean_hit_to_gene(hit):
    allele = clean_hit_to_allele(hit)
    if not allele:
        return ''
    gene = allele.split('*', 1)[0].strip()
    return '' if gene in missing_values else gene


def split_hit_field_to_alleles(value):
    value = (value or '').strip()
    if value in missing_values:
        return []

    # MixCR multi-hit fields are commonly delimited by comma, semicolon or pipe.
    # Do not split on '/', because some TCR gene names contain '/', e.g. TRAV23/DV6.
    parts = re.split(r'[;,|]', value)
    alleles = []
    for part in parts:
        allele = clean_hit_to_allele(part)
        if allele:
            alleles.append(allele)
    return alleles


def split_hit_field_to_genes(value):
    genes = []
    for allele in split_hit_field_to_alleles(value):
        gene = clean_hit_to_gene(allele)
        if gene:
            genes.append(gene)
    return genes


def get_first_nonempty_field(row, field_candidates):
    for field in field_candidates:
        value = row.get(field, '')
        if value and value.strip() not in missing_values:
            return field, value
    return None, ''


def get_cell_key(row, row_index):
    # Prefer true cell identifiers when present; otherwise fall back to row index.
    for field in ['cellId', 'Cell', 'cell', 'tagValueCELL', 'tagValueCell', 'cellGroup']:
        value = row.get(field, '')
        if value and value.strip() not in missing_values:
            return value.strip()
    return f"row_{row_index}"


def confidence_from_pct(pct):
    return "HIGH" if pct >= 80 else ("MEDIUM" if pct >= 50 else "LOW")


def validation_status_for_gene(gene, credible_genes, marginal_genes):
    if gene in credible_genes:
        return 'YES'
    if gene in marginal_genes:
        return 'MAYBE'
    return 'NO'


def run_validation_for_donor(donor, samples):
    analysis_dir = f"{base_analysis_dir}/{donor}"
    os.makedirs(analysis_dir, exist_ok=True)
    print("")
    print(f"========== VALIDATION FOR {donor}: {', '.join(samples)} ==========")
    print("STEP 9: Loading data...")

    # Load alleles_stats generated by mixcr findAlleles.
    alleles_data = {}
    alleles_file = f"{work_dir}/imgt/imgt_result.{donor}.alleles_stats.tsv"
    with open(alleles_file, 'r') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            gene_name = row.get('geneName', '')
            allele_name = row.get('alleleName', '')

            if not gene_name or not allele_name:
                continue

            if gene_name not in alleles_data:
                alleles_data[gene_name] = {}

            alleles_data[gene_name][allele_name] = {
                'enough_info': row.get('enoughInfo', 'false').lower() == 'true',
                'status': row.get('status', ''),
                'clones': safe_int(row.get('clonesCount', 0)),
                'naives': safe_int(row.get('naivesCount', 0)),
                'total': safe_int(row.get('totalClonesCountForGene', 0)),
                'segment': classify_gene_segment(gene_name),
            }

    # Extract real cell-level assignments from V, D, J and C hits.
    # This is gene-level support used for credibility filtering.
    print("STEP 10: Extracting real V/D/J/C gene assignments...")

    real_data = defaultdict(lambda: {'total': 0, 'segments': set(), 'source_fields': set()})
    counted_cell_gene_pairs = set()

    # This independent C-level structure preserves allele/suballele suffixes, e.g. TRBC1*01.
    c_allele_data = defaultdict(lambda: {
        'cells': set(),
        'rows': 0,
        'read_count': 0,
        'molecule_count': 0,
        'samples': set(),
        'source_fields': set(),
    })
    c_gene_cells = defaultdict(set)
    c_gene_rows = defaultdict(int)
    c_gene_source_fields = defaultdict(set)

    for sample in samples:
        cell_file = f"{work_dir}/imgt/imgt_result.{sample}.cell_alleles.tsv"
        if os.path.exists(cell_file):
            with open(cell_file, 'r') as f:
                reader = csv.DictReader(f, delimiter='\t')
                for row_index, row in enumerate(reader, start=1):
                    cell_key = get_cell_key(row, row_index)
                    read_count = safe_int(row.get('readCount', 0))
                    molecule_count = safe_int(
                        row.get('uniqueTagCount', row.get('uniqueTagCount Molecule', row.get('uniqueTagCount_Molecule', 0)))
                    )

                    for fallback_segment, field_candidates in segment_hit_fields.items():
                        source_field, value = get_first_nonempty_field(row, field_candidates)
                        if not source_field:
                            continue

                        for gene in split_hit_field_to_genes(value):
                            segment = classify_gene_segment(gene)
                            if segment == 'OTHER':
                                segment = fallback_segment

                            dedup_key = (sample, cell_key, gene)
                            if dedup_key not in counted_cell_gene_pairs:
                                real_data[gene]['total'] += 1
                                counted_cell_gene_pairs.add(dedup_key)

                            real_data[gene]['segments'].add(segment)
                            real_data[gene]['source_fields'].add(source_field)

                    # Constant-region allele/suballele report.
                    # Prefer bestCHit for quantitative counting to avoid overcounting all candidate hits.
                    c_source_field, c_value = get_first_nonempty_field(row, best_hit_fields['C'])
                    if not c_source_field:
                        # Fallback: if bestCHit is absent, use allCHitsWithScore but mark the source field.
                        c_source_field, c_value = get_first_nonempty_field(row, all_hit_fields['C'])

                    if c_source_field:
                        for c_allele in split_hit_field_to_alleles(c_value):
                            c_gene = clean_hit_to_gene(c_allele)
                            if not c_gene or classify_gene_segment(c_gene) != 'C':
                                continue

                            c_cell_key = (sample, cell_key, c_gene)
                            c_allele_key = (c_gene, c_allele)
                            c_gene_cells[c_gene].add(c_cell_key)
                            c_gene_rows[c_gene] += 1
                            c_gene_source_fields[c_gene].add(c_source_field)

                            c_allele_data[c_allele_key]['cells'].add((sample, cell_key, c_gene, c_allele))
                            c_allele_data[c_allele_key]['rows'] += 1
                            c_allele_data[c_allele_key]['read_count'] += read_count
                            c_allele_data[c_allele_key]['molecule_count'] += molecule_count
                            c_allele_data[c_allele_key]['samples'].add(sample)
                            c_allele_data[c_allele_key]['source_fields'].add(c_source_field)
        else:
            print(f"WARNING: Missing exported clone file: {cell_file}")

    # Categorize genes in alleles_stats by MixCR enoughInfo.
    print("STEP 11: Generating credibility report...")

    genes_with_info = {}
    genes_without_info = {}

    for gene, alleles in alleles_data.items():
        has_true = any(a['enough_info'] for a in alleles.values())
        if has_true:
            genes_with_info[gene] = alleles
        else:
            genes_without_info[gene] = alleles

    # Generate credibility report.
    credible_genes = set()
    marginal_genes = set()
    report_file = f"{analysis_dir}/credibility_report.tsv"
    all_report_genes = sorted(set(alleles_data.keys()) | set(real_data.keys()))

    with open(report_file, 'w') as f:
        f.write("Gene\tSegmentType\tCredible\tReason\tCells_in_Data\tValidation_Status\tEnoughInfo\tMixCR_Allele_Statuses\tSourceHitFields\n")

        for gene in all_report_genes:
            cell_count = real_data[gene]['total'] if gene in real_data else 0
            segment_values = set()
            if gene in real_data:
                segment_values.update(real_data[gene]['segments'])
            if gene in alleles_data:
                segment_values.update(a['segment'] for a in alleles_data[gene].values())
            segment_type = ",".join(sorted(segment_values)) if segment_values else classify_gene_segment(gene)

            mixcr_statuses = sorted(
                set(a['status'] for a in alleles_data.get(gene, {}).values() if a['status'])
            )
            mixcr_status = ",".join(mixcr_statuses) if mixcr_statuses else "NA"

            source_fields = sorted(real_data[gene]['source_fields']) if gene in real_data else []
            source_fields_text = ",".join(source_fields) if source_fields else "NA"

            if gene in genes_with_info:
                credible = "YES"
                reason = "Has enoughInfo=true"
                validation_status = "RELIABLE"
                credible_genes.add(gene)
            else:
                if cell_count < 10:
                    credible = "NO"
                    reason = "Too few cells (<10)"
                    validation_status = "UNRELIABLE"
                elif cell_count < 50:
                    credible = "MAYBE"
                    reason = "Few cells (10-50), use with caution"
                    validation_status = "MARGINAL"
                    marginal_genes.add(gene)
                else:
                    credible = "YES"
                    reason = f"Sufficient cells ({cell_count}), likely reliable despite MixCR warning"
                    validation_status = "PROBABLY_OK"
                    credible_genes.add(gene)

            enough_info = "true" if gene in genes_with_info else "false"
            f.write(
                f"{gene}\t{segment_type}\t{credible}\t{reason}\t{cell_count}\t"
                f"{validation_status}\t{enough_info}\t{mixcr_status}\t{source_fields_text}\n"
            )

    print(f"✓ Report: {report_file}")
    print(f"  Credible genes: {len(credible_genes)}")
    print(f"  Marginal genes: {len(marginal_genes)}")
    print(f"  Genes with real V/D/J/C assignments: {len(real_data)}")
    print(f"  TRAJ/TRBJ/TRAC/TRBC genes in real assignments: {sum(1 for g in real_data if g.startswith(('TRAJ', 'TRBJ', 'TRAC', 'TRBC')))}")

    # Filter alleles_stats. Note: C alleles are usually absent from findAlleles alleles_stats.tsv,
    # so C suballeles are added through the independent constant-region reports below.
    credible_file = f"{analysis_dir}/alleles_stats_CREDIBLE_ONLY.tsv"
    comprehensive_file = f"{analysis_dir}/alleles_stats_CREDIBLE_PLUS_MARGINAL.tsv"

    with open(alleles_file, 'r') as f_in, open(credible_file, 'w') as f_out:
        reader = csv.DictReader(f_in, delimiter='\t')
        writer = csv.DictWriter(f_out, fieldnames=reader.fieldnames, delimiter='\t')
        writer.writeheader()
        for row in reader:
            if row.get('geneName', '') in credible_genes:
                writer.writerow(row)

    with open(alleles_file, 'r') as f_in, open(comprehensive_file, 'w') as f_out:
        reader = csv.DictReader(f_in, delimiter='\t')
        writer = csv.DictWriter(f_out, fieldnames=reader.fieldnames, delimiter='\t')
        writer.writeheader()
        for row in reader:
            gene = row.get('geneName', '')
            if gene in credible_genes or gene in marginal_genes:
                writer.writerow(row)

    print(f"✓ Filtered files created:")
    print(f"  - {credible_file}")
    print(f"  - {comprehensive_file}")

    # Build findAlleles-only dominant summary for V/D/J genes present in credible_file.
    print("STEP 12: Generating findAlleles-only dominant allele summary...")

    findalleles_grouped = defaultdict(list)
    with open(credible_file) as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            gene = row.get('geneName', '')
            allele = row.get('alleleName', '')
            clones = safe_int(row.get('clonesCount', 0))
            total = safe_int(row.get('totalClonesCountForGene', 0))
            status = row.get('status', '')

            if gene and allele and total > 0:
                findalleles_grouped[gene].append({
                    'allele': allele,
                    'support': clones,
                    'total': total,
                    'status': status,
                    'segment': classify_gene_segment(gene),
                    'support_unit': 'clones',
                    'evidence_source': 'findAlleles',
                })

    findalleles_summary_file = f"{analysis_dir}/dominant_alleles_summary_findAlleles_only.tsv"
    findalleles_dominant_rows = []

    for gene, alleles in sorted(findalleles_grouped.items()):
        active = [a for a in alleles if a['status'] != removed_status]
        if not active:
            continue

        dominant = max(active, key=lambda x: x['support'])
        total = max(a['total'] for a in active)
        pct = round(dominant['support'] / total * 100, 1) if total > 0 else 0
        confidence = confidence_from_pct(pct)
        segment_type = classify_gene_segment(gene)

        if pct < 95:
            all_options_pct = "; ".join(
                f"{a['allele']}:{a['support']}/{total} ({round(a['support'] / total * 100, 1)}%)"
                for a in sorted(active, key=lambda x: x['support'], reverse=True)
            )
        else:
            all_options_pct = ""

        findalleles_dominant_rows.append({
            'geneName': gene,
            'segmentType': segment_type,
            'dominantAllele': dominant['allele'],
            'dominantSupportCount': dominant['support'],
            'totalSupportForGene': total,
            'supportUnit': 'clones',
            'dominantPct': f"{pct}%",
            'nAllelesTestedOrObserved': len(active),
            'confidence': confidence,
            'evidenceSource': 'findAlleles',
            'validationStatus': validation_status_for_gene(gene, credible_genes, marginal_genes),
            'allAlleleOptionsPct_ifDominantLt95': all_options_pct,
        })

    with open(findalleles_summary_file, 'w', newline='') as f:
        fieldnames = [
            'geneName',
            'segmentType',
            'dominantAllele',
            'dominantSupportCount',
            'totalSupportForGene',
            'supportUnit',
            'dominantPct',
            'nAllelesTestedOrObserved',
            'confidence',
            'evidenceSource',
            'validationStatus',
            'allAlleleOptionsPct_ifDominantLt95',
        ]
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter='\t')
        writer.writeheader()
        writer.writerows(findalleles_dominant_rows)

    # Constant-region C allele/suballele summaries from exported bestCHit assignments.
    print("STEP 13: Generating constant-region C allele/suballele summaries from bestCHit...")

    c_alleles_summary_file = f"{analysis_dir}/constant_region_alleles_summary.tsv"
    c_dominant_summary_file = f"{analysis_dir}/constant_region_dominant_alleles_summary.tsv"

    c_rows = []
    for (gene, allele), data in sorted(c_allele_data.items()):
        total_cells_for_gene = len(c_gene_cells[gene])
        cells_count = len(data['cells'])
        pct = round(cells_count / total_cells_for_gene * 100, 1) if total_cells_for_gene > 0 else 0

        c_rows.append({
            'geneName': gene,
            'segmentType': 'C',
            'alleleName': allele,
            'cellsCount': cells_count,
            'totalCellsForGene': total_cells_for_gene,
            'allelePct': f"{pct}%",
            'rowsCount': data['rows'],
            'readCountSum': data['read_count'],
            'uniqueMoleculeCountSum': data['molecule_count'],
            'nSamples': len(data['samples']),
            'samples': ",".join(sorted(data['samples'])),
            'sourceFields': ",".join(sorted(data['source_fields'])),
            'validationStatus': validation_status_for_gene(gene, credible_genes, marginal_genes),
        })

    with open(c_alleles_summary_file, 'w', newline='') as f:
        fieldnames = [
            'geneName',
            'segmentType',
            'alleleName',
            'cellsCount',
            'totalCellsForGene',
            'allelePct',
            'rowsCount',
            'readCountSum',
            'uniqueMoleculeCountSum',
            'nSamples',
            'samples',
            'sourceFields',
            'validationStatus',
        ]
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter='\t')
        writer.writeheader()
        writer.writerows(c_rows)

    c_dominant_rows = []
    for gene in sorted(c_gene_cells.keys()):
        gene_alleles = [row for row in c_rows if row['geneName'] == gene]
        if not gene_alleles:
            continue

        dominant = max(gene_alleles, key=lambda x: safe_int(x['cellsCount']))
        total = safe_int(dominant['totalCellsForGene'])
        dominant_support = safe_int(dominant['cellsCount'])
        pct = round(dominant_support / total * 100, 1) if total > 0 else 0
        confidence = confidence_from_pct(pct)

        if pct < 95:
            all_options_pct = "; ".join(
                f"{row['alleleName']}:{row['cellsCount']}/{total} ({row['allelePct']})"
                for row in sorted(gene_alleles, key=lambda x: safe_int(x['cellsCount']), reverse=True)
            )
        else:
            all_options_pct = ""

        c_dominant_rows.append({
            'geneName': gene,
            'segmentType': 'C',
            'dominantAllele': dominant['alleleName'],
            'dominantSupportCount': dominant_support,
            'totalSupportForGene': total,
            'supportUnit': 'cells',
            'dominantPct': f"{pct}%",
            'nAllelesTestedOrObserved': len(gene_alleles),
            'confidence': confidence,
            'evidenceSource': 'bestCHit',
            'validationStatus': validation_status_for_gene(gene, credible_genes, marginal_genes),
            'allAlleleOptionsPct_ifDominantLt95': all_options_pct,
        })

    with open(c_dominant_summary_file, 'w', newline='') as f:
        fieldnames = [
            'geneName',
            'segmentType',
            'dominantAllele',
            'dominantSupportCount',
            'totalSupportForGene',
            'supportUnit',
            'dominantPct',
            'nAllelesTestedOrObserved',
            'confidence',
            'evidenceSource',
            'validationStatus',
            'allAlleleOptionsPct_ifDominantLt95',
        ]
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter='\t')
        writer.writeheader()
        writer.writerows(c_dominant_rows)

    # Combined final report: findAlleles V/D/J plus C suballeles from bestCHit.
    print("STEP 14: Generating combined dominant allele summary including C suballeles...")

    summary_file = f"{analysis_dir}/dominant_alleles_summary.tsv"
    combined_rows = []
    combined_rows.extend(findalleles_dominant_rows)
    combined_rows.extend(row for row in c_dominant_rows if row['validationStatus'] in {'YES', 'MAYBE'})

    segment_order = {'V': 0, 'D': 1, 'J': 2, 'C': 3, 'OTHER': 4}
    combined_rows.sort(key=lambda x: (segment_order.get(x['segmentType'], 99), x['geneName'], x['dominantAllele']))

    with open(summary_file, 'w', newline='') as f:
        fieldnames = [
            'geneName',
            'segmentType',
            'dominantAllele',
            'dominantSupportCount',
            'totalSupportForGene',
            'supportUnit',
            'dominantPct',
            'nAllelesTestedOrObserved',
            'confidence',
            'evidenceSource',
            'validationStatus',
            'allAlleleOptionsPct_ifDominantLt95',
        ]
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter='\t')
        writer.writeheader()
        writer.writerows(combined_rows)

    print(f"✓ Dominant allele summary: {summary_file}")
    print(f"✓ findAlleles-only dominant summary: {findalleles_summary_file}")
    print(f"✓ Constant-region allele summary: {c_alleles_summary_file}")
    print(f"✓ Constant-region dominant summary: {c_dominant_summary_file}")
    print(f"  C genes with observed allele/suballele assignments: {len(c_gene_cells)}")
    print(f"  C allele/suballele rows: {len(c_rows)}")
    print(f"  TRAC/TRBC genes in combined summary: {sum(1 for row in combined_rows if row['geneName'].startswith(('TRAC', 'TRBC')))}")


for donor, samples in donor_samples.items():
    run_validation_for_donor(donor, samples)

VALIDATION_SCRIPT

#summary
log_section "FINAL SUMMARY"

echo ""
echo "✓ Pipeline complete!"
echo ""
echo "Results in: ${WORK_DIR}/"
echo "  - imgt/imgt_result.<Donor>.alleles_stats.tsv (per-donor MixCR findAlleles output; mainly V/J alleles)"
echo "  - imgt/imgt_result.<Sample>.cell_alleles.tsv (exported clone/cell hits including C hits)"
echo ""
echo "Validation in: ${WORK_DIR}/validation/<Donor>/"
echo "  - credibility_report.tsv (segment-aware V/D/J/C credibility breakdown)"
echo "  - alleles_stats_CREDIBLE_ONLY.tsv (credible genes present in alleles_stats.tsv)"
echo "  - alleles_stats_CREDIBLE_PLUS_MARGINAL.tsv (credible + marginal genes present in alleles_stats.tsv)"
echo "  - dominant_alleles_summary_findAlleles_only.tsv (V/D/J dominant alleles from findAlleles)"
echo "  - constant_region_alleles_summary.tsv (TRAC/TRBC allele/suballele support from bestCHit)"
echo "  - constant_region_dominant_alleles_summary.tsv (dominant TRAC/TRBC suballeles from bestCHit)"
echo "  - dominant_alleles_summary.tsv (combined V/D/J + C dominant allele summary)"
echo ""