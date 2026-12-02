#!/bin/bash
# =============================================================================
# Test of the Java temp folder inside an image: the insert_size rule (Picard
# CollectInsertSizeMetrics, which writes an R script to its temp folder) runs
# with a tmpdir where a folder named "?" cannot be created. Used by
# tests/ci_checks.sh.
#
#   bash tests/java_tmpdir_test.sh IMAGE RESOURCES_DIR
#
# The container runs as a user ID with no entry in /etc/passwd, so Java sets
# user.name to "?", and htsjdk puts its temp files in <java.io.tmpdir>/<user.name>.
# On NTFS or exFAT a folder named "?" is not allowed and Picard failed. Here a
# regular file named "?" in the tmpdir blocks that folder on any filesystem.
# Checked: without -Duser.name the same Picard command fails (control, when
# user.name is "?"); the workflow rule succeeds, passes -Duser.name=hemaclone
# and writes its temp files to <tmpdir>/hemaclone.
# =============================================================================

set -euo pipefail

[[ $# -eq 2 ]] || { echo "usage: bash tests/java_tmpdir_test.sh IMAGE RESOURCES_DIR" >&2; exit 1; }
IMAGE="$1"
RESOURCES="$(cd "$2" && pwd)"
IMAGE_HOME="/opt/hemaclone"
PAIRS=200

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
mkdir -p "${WORK}/project/fastq" "${WORK}/tmp"
# A file, not a folder, named "?": htsjdk cannot create its default temp folder
touch "${WORK}/tmp/?"

cat > "${WORK}/settings.yaml" <<EOF
tools:
  gatk_version: null
reference:
  dir: ${RESOURCES}
tmpdir: ${WORK}/tmp
EOF
docker run --rm -u "$(id -u):$(id -g)" \
    -v "${WORK}:${WORK}" -v "${RESOURCES}:${RESOURCES}" -w "${WORK}/project" -e HOME=/tmp \
    "$IMAGE" bash -c "
set -euo pipefail
python - <<'PY'
import random, yaml
random.seed(3)
ref = {}
name = None
for line in open('${RESOURCES}/Homo_sapiens_assembly38.fasta'):
    line = line.strip()
    if line.startswith('>'):
        name = line[1:].split()[0]
        ref[name] = []
    else:
        ref[name].append(line)
chr1 = ''.join(ref['chr1'])
comp = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
def revcomp(s):
    return ''.join(comp[b] for b in reversed(s))
with open('reads.sam', 'w') as sam:
    sam.write('@HD\tVN:1.6\tSO:unsorted\n@RG\tID:orig\tSM:SIMJ\tLB:libJ\tPL:ILLUMINA\n')
    for i in range($PAIRS):
        start = random.randint(1000, 17000)
        gap = random.randint(100, 300)
        r1 = chr1[start:start + 100]
        r2 = revcomp(chr1[start + 100 + gap:start + 200 + gap])
        sam.write(f'p{i}\t77\t*\t0\t0\t*\t*\t0\t0\t{r1}\t' + 'I' * 100 + '\tRG:Z:orig\n')
        sam.write(f'p{i}\t141\t*\t0\t0\t*\t*\t0\t0\t{r2}\t' + 'I' * 100 + '\tRG:Z:orig\n')
s = yaml.safe_load(open('${WORK}/settings.yaml'))
cfg = yaml.safe_load(open('${IMAGE_HOME}/config/config.yaml'))
s['job_sizes'] = {k: {'threads': 1, 'mem_mb': 1000} for k in cfg['job_sizes']}
yaml.safe_dump(s, open('${WORK}/settings.yaml', 'w'))
PY
samtools view -b -o fastq/SIMJ.bam reads.sam
python ${IMAGE_HOME}/workflow/scripts/make_samplesheet.py --fastq-dir fastq --out config/samples.tsv
snakemake qc/bam/SIMJ.insert_size_metrics.txt \
    --snakefile ${IMAGE_HOME}/workflow/Snakefile --directory . \
    --workflow-profile ${IMAGE_HOME}/config/profile \
    --cores 2 --resources mem_mb=3000 \
    --configfile ${WORK}/settings.yaml --config samples=config/samples.tsv \
    --quiet rules

user_name=\$(java -XshowSettings:properties -version 2>&1 | awk -F' = ' '/user.name/ { print \$2 }')
echo \"user.name in the container: \$user_name\"

echo 'Control: the same Picard command without -Duser.name'
if [ \"\$user_name\" = '?' ]; then
    if gatk --java-options '-Xmx1g -Djava.io.tmpdir=${WORK}/tmp' CollectInsertSizeMetrics \
        -I bam/SIMJ.markdup.bam -O control.txt -H control.pdf -M 0.5 \
        --VALIDATION_STRINGENCY LENIENT > control.log 2>&1; then
        echo 'ERROR: the control did not fail: the test does not reproduce the problem' >&2
        exit 1
    fi
    grep -q 'creating R script file' control.log \
        || { tail -20 control.log >&2; echo 'ERROR: the control failed for another reason' >&2; exit 1; }
    echo 'Control failed as expected (R script file not created).'
else
    echo 'user.name is not ?, control skipped'
fi

[ -s qc/bam/SIMJ.insert_size_metrics.txt ] || { echo 'ERROR: no insert size metrics' >&2; exit 1; }
[ -s qc/bam/SIMJ.insert_size_histogram.pdf ] || { echo 'ERROR: no insert size histogram' >&2; exit 1; }
grep -q -- '-Duser.name=hemaclone' logs/insert_size/SIMJ.log \
    || { echo 'ERROR: the insert_size command has no -Duser.name=hemaclone' >&2; exit 1; }
[ -d '${WORK}/tmp/hemaclone' ] || { echo 'ERROR: no hemaclone folder in the tmpdir' >&2; exit 1; }
echo 'insert_size ran with temp files in <tmpdir>/hemaclone.'
"
echo "Java temp folder test passed."
