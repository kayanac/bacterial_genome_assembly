#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 2 || $# -gt 3 || ( $# -eq 3 && $3 != --reuse-checkm2 ) ]]; then
  echo "Usage: $0 DB_ROOT SETUP_TMP [--reuse-checkm2]" >&2
  exit 2
fi

DB_ROOT=$1
SETUP_TMP=$2
PROJECT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)

if [[ "$DB_ROOT" != /* || "$SETUP_TMP" != /* ]]; then
  echo "DB_ROOT and SETUP_TMP must be absolute paths." >&2
  exit 2
fi
REUSE_CHECKM2=${3:-}
CHECKM2_DATABASE="$DB_ROOT/checkm2/CheckM2_database/uniref100.KO.1.dmnd"
if [[ -n "$REUSE_CHECKM2" ]]; then
  if [[ ! -d "$DB_ROOT" || ! -s "$CHECKM2_DATABASE" || -e "$DB_ROOT/sha256sums.txt" || -e "$DB_ROOT/database_snapshot.tsv" ]]; then
    echo "Cannot reuse CheckM2: expected an incomplete setup with a non-empty $CHECKM2_DATABASE." >&2
    exit 2
  fi
  if [[ -d "$DB_ROOT/mash" ]]; then
    if [[ -e "$DB_ROOT/mash/refseq_plasmids.msh" || -e "$DB_ROOT/mash/refseq_genomes_and_plasmids.msh" ]]; then
      echo "Cannot reuse CheckM2: Mash sketch output already exists; inspect the partial setup before continuing." >&2
      exit 2
    fi
    unexpected=$(find "$DB_ROOT/mash" -type f ! \
      \( -name 'RefSeqSketches_238.msh' \
         -o -name 'RefSeqSketches_238.msh.gz' \
         -o -name 'plasmid_index.html' \
         -o -name 'plasmid_urls.txt' \
         -o -name 'plasmid_fastas.txt' \
         -o -name 'plasmid.*.genomic.fna.gz' \
         -o -name 'index.html' \
         -o -name 'robots.txt' \) -print -quit)
    if [[ -n "$unexpected" ]]; then
      echo "Cannot reuse CheckM2: unexpected file in Mash directory: $unexpected" >&2
      exit 2
    fi
  fi
elif [[ "$DB_ROOT" == / || -e "$DB_ROOT" ]]; then
  echo "DB_ROOT must be a new, unused path: $DB_ROOT" >&2
  exit 2
fi
CONTAINER_ENGINE=${CONTAINER_ENGINE:-}
if [[ -z "$CONTAINER_ENGINE" ]]; then
  if command -v singularity >/dev/null 2>&1; then
    CONTAINER_ENGINE=singularity
  elif command -v apptainer >/dev/null 2>&1; then
    CONTAINER_ENGINE=apptainer
  else
    echo "SingularityCE or Apptainer is required to prepare the databases." >&2
    exit 127
  fi
fi
for image in checkm2 mash; do
  if [[ ! -r "$PROJECT_DIR/images/${image}.sif" ]]; then
    echo "Missing container image: $PROJECT_DIR/images/${image}.sif" >&2
    exit 1
  fi
done
for command_name in curl find gzip md5sum python3 sha256sum sort xargs; do
  if ! command -v "$command_name" >/dev/null 2>&1; then
    echo "Required command not found: $command_name" >&2
    exit 127
  fi
done

if [[ -z "$REUSE_CHECKM2" ]]; then
  mkdir -- "$DB_ROOT"
fi
mkdir -p -- "$SETUP_TMP"
DB_ROOT=$(cd -- "$DB_ROOT" && pwd -P)
SETUP_TMP=$(cd -- "$SETUP_TMP" && pwd -P)
mkdir -p "$DB_ROOT/checkm2" "$DB_ROOT/mash/plasmid_fastas"

if [[ -z "$REUSE_CHECKM2" ]]; then
  "$CONTAINER_ENGINE" exec --cleanenv \
    --bind "$DB_ROOT:$DB_ROOT" \
    --bind "$SETUP_TMP:$SETUP_TMP" \
    --env "TMPDIR=$SETUP_TMP" \
    "$PROJECT_DIR/images/checkm2.sif" \
    checkm2 database --download --path "$DB_ROOT/checkm2" --no_write_json_db
else
  echo "Reusing existing CheckM2 database; its original download must have completed successfully."
fi

CHECKM2_DATABASE="$DB_ROOT/checkm2/CheckM2_database/uniref100.KO.1.dmnd"
if [[ ! -s "$CHECKM2_DATABASE" ]]; then
  echo "CheckM2 database download did not create $CHECKM2_DATABASE" >&2
  exit 1
fi

MASH_DIR="$DB_ROOT/mash"
REFSEQ_ARCHIVE="$MASH_DIR/RefSeqSketches_238.msh.gz"
if [[ ! -s "$REFSEQ_ARCHIVE" ]]; then
  curl --fail --location --retry 3 --continue-at - \
    --output "$REFSEQ_ARCHIVE" \
    "https://zenodo.org/records/24207943/files/RefSeqSketches_238.msh.gz"
fi
printf '%s  %s\n' \
  '33c3aca8320234a036f31ba1058d5131' \
  "$REFSEQ_ARCHIVE" | md5sum --check -
if [[ ! -s "$MASH_DIR/RefSeqSketches_238.msh" ]]; then
  gzip --keep --decompress "$REFSEQ_ARCHIVE"
fi

PLASMID_INDEX="$MASH_DIR/plasmid_index.html"
PLASMID_URLS="$MASH_DIR/plasmid_urls.txt"
curl --fail --location --retry 3 \
  --output "$PLASMID_INDEX" \
  'https://ftp.ncbi.nlm.nih.gov/refseq/release/plasmid/'

python3 - "$PLASMID_INDEX" > "$PLASMID_URLS" <<'PY'
from html.parser import HTMLParser
from urllib.parse import urljoin, urlparse
import re
import sys

base = "https://ftp.ncbi.nlm.nih.gov/refseq/release/plasmid/"
pattern = re.compile(r"plasmid(?:\.\d+)+\.genomic\.fna\.gz$")

class Hrefs(HTMLParser):
    def __init__(self):
        super().__init__()
        self.urls = set()

    def handle_starttag(self, tag, attrs):
        if tag != "a":
            return
        href = dict(attrs).get("href", "")
        url = urljoin(base, href)
        name = urlparse(url).path.rsplit("/", 1)[-1]
        if urlparse(url).netloc == urlparse(base).netloc and pattern.fullmatch(name):
            self.urls.add(url)

parser = Hrefs()
with open(sys.argv[1], encoding="utf-8") as index:
    parser.feed(index.read())
for url in sorted(parser.urls):
    print(url)
PY

if [[ ! -s "$PLASMID_URLS" ]]; then
  echo "No RefSeq plasmid genomic FASTA archives were listed at $PLASMID_INDEX" >&2
  exit 1
fi

download_plasmid() {
  local url=$1
  local name=${url##*/}
  local target="$MASH_DIR/plasmid_fastas/$name"
  if [[ -s "$target" ]] && gzip --test "$target" 2>/dev/null; then
    echo "Already downloaded and verified: $name"
    return
  fi
  curl --fail --location --retry 3 --continue-at - \
    --output "$target" "$url"
}
if [[ ! "${DOWNLOAD_JOBS:-4}" =~ ^[1-9][0-9]*$ ]]; then
  echo "DOWNLOAD_JOBS must be a positive integer." >&2
  exit 2
fi
export MASH_DIR
export -f download_plasmid
xargs -r -P "${DOWNLOAD_JOBS:-4}" -I '{}' \
  bash -c 'download_plasmid "$1"' _ '{}' < "$PLASMID_URLS"

rm -f -- "$MASH_DIR/plasmid_fastas/index.html" \
  "$MASH_DIR/plasmid_fastas/robots.txt"

PLASMID_LIST="$MASH_DIR/plasmid_fastas.txt"
find "$MASH_DIR/plasmid_fastas" -type f -name 'plasmid.*.genomic.fna.gz' -print \
  | sort > "$PLASMID_LIST"
if [[ ! -s "$PLASMID_LIST" ]]; then
  echo "No RefSeq plasmid FASTA archives were downloaded." >&2
  exit 1
fi
while IFS= read -r fasta; do
  gzip --test "$fasta"
done < "$PLASMID_LIST"

"$CONTAINER_ENGINE" exec --cleanenv \
  --bind "$DB_ROOT:$DB_ROOT" \
  --bind "$SETUP_TMP:$SETUP_TMP" \
  --env "TMPDIR=$SETUP_TMP" \
  "$PROJECT_DIR/images/mash.sif" \
  mash sketch -p "${MASH_CPUS:-4}" -i -k 21 -s 1000 \
    -l "$PLASMID_LIST" -o "$MASH_DIR/refseq_plasmids"

"$CONTAINER_ENGINE" exec --cleanenv \
  --bind "$DB_ROOT:$DB_ROOT" \
  "$PROJECT_DIR/images/mash.sif" \
  mash paste "$MASH_DIR/refseq_genomes_and_plasmids" \
    "$MASH_DIR/RefSeqSketches_238.msh" \
    "$MASH_DIR/refseq_plasmids.msh"

if [[ ! -s "$MASH_DIR/refseq_genomes_and_plasmids.msh" ]]; then
  echo "Combined Mash database was not created." >&2
  exit 1
fi

{
  printf 'snapshot_date_utc\t%s\n' "$(date -u +%F)"
  printf 'checkm2_database_version\t1.1.0\n'
  printf 'mash_refseq_genomes_version\t238\n'
  printf 'mash_refseq_plasmids_source\tNCBI RefSeq release/plasmid\n'
  printf 'mash_refseq_plasmid_files\t%s\n' "$(wc -l < "$PLASMID_LIST" | tr -d ' ')"
} > "$DB_ROOT/database_snapshot.tsv"

(
  cd "$DB_ROOT"
  find checkm2 mash -type f ! -name sha256sums.txt -print0 \
    | sort -z | xargs -0 sha256sum
) > "$DB_ROOT/sha256sums.txt"

printf 'Prepared databases under %s\n' "$DB_ROOT"
printf 'CheckM2: %s\n' "$CHECKM2_DATABASE"
printf 'Mash:    %s\n' "$MASH_DIR/refseq_genomes_and_plasmids.msh"
printf 'Snapshot metadata: %s\n' "$DB_ROOT/database_snapshot.tsv"
printf 'Checksums: %s\n' "$DB_ROOT/sha256sums.txt"
