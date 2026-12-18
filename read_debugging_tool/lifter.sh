#!/usr/bin/env bash
# Report the contig hit by each long read's primary alignment (minimap2, PAF).
set -euo pipefail

usage() {
    cat >&2 <<EOF
Usage: $(basename "$0") [-r regions.bed] [-o out.tsv] [-t threads] [-x preset] [-c] -b <bam_list.txt> -f <ref.fa> 

Extracts long-reads from a set of bam files and realigns quickly (contig hit name only) to new reference
  -b FILE text file of paths to bam files, one per line
  -f FILE new reference.fasta to align to
  -o FILE output text file (/dev/stdout)
  -t INT  available threads (1)
  -r FILE only realign reads whose existing alignment overlaps these BED regions.
          Coordinates refer to the reference the input BAMs were aligned to.
  -x STR  force one minimap2 preset for all BAMs (map-hifi, map-ont, lr:hq)
          default: detected per BAM from the @RG PL: header tag
  -c      do base-level alignment (slower, better at telling haplotypes apart)
EOF
    exit 1
}
die() { echo "ERROR: $*" >&2; exit 1; }

forced="" ; regions="" ; extra=() ; list="" ; ref="" ; out="/dev/stdout" ; threads=1
while getopts "b:f:o:r:t:x:ch" opt; do
    case $opt in
        r) regions=$OPTARG ;;
        x) forced=$OPTARG ;;
        c) extra+=(-c) ;;
        b) list=$OPTARG ;;
        f) ref=$OPTARG ;;
        o) out=$OPTARG ;;
        t) threads=$OPTARG ;;
        *) usage ;;
    esac
done

for tool in samtools minimap2; do
    command -v "$tool" >/dev/null || die "$tool not found in PATH"
done
[[ -r $list ]] || die "cannot read bam list $list"
[[ -r $ref ]]  || die "cannot read ref fasta $ref"
[[ $threads =~ ^[1-9][0-9]*$ ]] || die "threads must be a positive integer"

tmpdir=$(mktemp -d "$out.tmp.XXXXXX")
trap 'rm -rf "$tmpdir"' EXIT

# Clean up the BED (comments, CRLF, extra columns) and reject malformed lines
bed=""
if [[ -n $regions ]]; then
    [[ -r $regions ]] || die "cannot read $regions"
    bed=$tmpdir/regions.bed
    awk '{ sub(/\r$/, "") }
        /^[[:space:]]*$/ || /^(#|track |browser )/ { next }
        NF < 3 || $2 !~ /^[0-9]+$/ || $3 !~ /^[0-9]+$/ || $3+0 <= $2+0 {
            print "ERROR: bad BED line " NR ": " $0 > "/dev/stderr"; exit 1 }
        { print $1 "\t" $2 "\t" $3 }' "$regions" > "$bed"
    [[ -s $bed ]] || die "no regions in $regions"
fi

# samtools silently returns nothing for unknown contigs, so check the names
check_contigs() {
    local bam=$1 missing total
    missing=$({ samtools view -H "$bam"; cat "$bed"; } | awk -F'\t' '
        $1 == "@SQ" { for (i = 2; i <= NF; i++) if ($i ~ /^SN:/) ok[substr($i, 4)] = 1; next }
        /^@/ { next }
        !($1 in ok) && !seen[$1]++ { print $1 }')
    [[ -z $missing ]] && return
    total=$(cut -f1 "$bed" | sort -u | wc -l)
    if (( $(wc -l <<<"$missing") == total )); then
        die "no BED contig is in the header of $bam (unaligned BAM, or different naming?)"
    fi
    echo "WARNING: BED contigs absent from $bam: ${missing//$'\n'/ }" >&2
}

# Group BAMs by preset, checking them all before any slow work starts
declare -A groups=()
while IFS= read -r bam || [[ -n $bam ]]; do
    bam=${bam%$'\r'}
    [[ -z $bam || $bam == \#* ]] && continue
    [[ -r $bam ]] || die "cannot read BAM: $bam"
    header=$(samtools view -H "$bam") || die "bad BAM header: $bam"
    [[ -z $bed ]] || check_contigs "$bam"
    preset=$forced
    if [[ -z $preset ]]; then
        if   grep -qi $'^@RG.*\tPL:PACBIO' <<<"$header"; then preset=map-hifi
        elif grep -qiE $'^@RG.*\tPL:(ONT|NANOPORE)' <<<"$header"; then preset=map-ont
        else die "no PL: tag in $bam; specify the preset with -x"
        fi
    fi
    groups[$preset]+="$bam"$'\n'
done < "$list"
[[ ${#groups[@]} -gt 0 ]] || die "no BAM files listed in $list"

# FASTQ of every read with a primary or supplementary alignment in the regions.
# The whole read comes from its primary record, which may lie outside them.
extract_regions() {
    local bam=$1 names=$tmpdir/names fetch=$tmpdir/fetch.bed wanted found
    local use_index=() limit=()
    if [[ -e $bam.bai || -e ${bam%.bam}.bai || -e $bam.csi || -e ${bam%.bam}.csi ]]; then
        use_index=(-M)
    else
        echo "[extract] no index for $bam, scanning the whole file" >&2
    fi

    # Pass 1: names of overlapping reads (skipping secondary and unmapped).
    # For supplementary hits, the SA tag says where the primary record is.
    cp "$bed" "$fetch"
    samtools view -@ "$threads" ${use_index[@]+"${use_index[@]}"} -L "$bed" -F 0x104 "$bam" |
        awk -F'\t' -v fetch="$fetch" '{
            print $1
            if (int($2 / 2048) % 2)
                for (i = 12; i <= NF; i++)
                    if ($i ~ /^SA:Z:/) {
                        split(substr($i, 6), sa, ",")
                        print sa[1] "\t" sa[2] - 1 "\t" sa[2] >> fetch
                    }
        }' | sort -u > "$names"
    wanted=$(wc -l < "$names")
    echo "[extract] $bam: $wanted reads overlap the regions" >&2
    (( wanted > 0 )) || return 0

    # Pass 2: fetch primaries by index; scan everything if any are not found
    if (( ${#use_index[@]} )); then
        limit=(-M -L "$fetch")
        found=$(samtools view -@ "$threads" "${limit[@]}" -N "$names" -F 0x900 "$bam" |
            cut -f1 | sort -u | wc -l)
        if (( found < wanted )); then
            echo "[extract] $((wanted - found)) primaries not found by index, scanning all" >&2
            limit=()
        fi
    fi
    samtools view -u -@ "$threads" ${limit[@]+"${limit[@]}"} -N "$names" -F 0x900 "$bam" |
        samtools fastq -n -
}

# Each read once, from its primary record (secondary/supplementary skipped)
extract() {
    local bam
    while IFS= read -r bam; do
        [[ -z $bam ]] && continue
        echo "[extract] $bam" >&2
        # no "|| exit" on these calls: it would switch off set -e inside them
        if [[ -n $bed ]]; then
            extract_regions "$bam"
        else
            samtools fastq -n -F 0x900 "$bam"
        fi
    done <<<"$1"
}

# A split read has several primary PAF lines (consecutive in the output).
# Keep the one with the highest score: AS with -c, otherwise chaining score s1.
best_hit() {
    awk 'BEGIN { FS = OFS = "\t" }
    function flush() { if (read != "") print read, ctg, mapq, s1, s2 }
    {
        a = ""; c = 0; second = 0
        for (i = 13; i <= NF; i++) {
            if      ($i ~ /^AS:i:/) a = substr($i, 6)
            else if ($i ~ /^s1:i:/) c = substr($i, 6)
            else if ($i ~ /^s2:i:/) second = substr($i, 6)
        }
        score = (a != "" ? a : c) + 0
        if ($1 != read) { flush(); read = $1; best = -1 }
        if (score > best) { best = score; ctg = $6; mapq = $12; s1 = c; s2 = second }
    }
    END { flush() }'
}

result=$tmpdir/out.tsv
printf 'read_id\tcontig\tmapq\tchain_score\tsecond_chain_score\n' > "$result"

for preset in "${!groups[@]}"; do
    echo "[map] preset $preset" >&2
    # -I 100G keeps a diploid genome in ONE index part, so haplotypes compete
    extract "${groups[$preset]}" |
        minimap2 -x "$preset" -t "$threads" -I 100G --secondary=no --paf-no-hit \
            ${extra[@]+"${extra[@]}"} "$ref" - |
        best_hit >> "$result"
done

mv "$result" "$out"
echo "[done] $out ($(($(wc -l < "$out") - 1)) reads)" >&2
