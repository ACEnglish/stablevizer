
# Parameters
# Set the refeference
set -euo pipefail

# Set the region of interest
chrom=""
start_pos=""
end_pos=""
# How much buffer upstream/downstream to build the flanks
BUFF=200
# prefix to output files
output="output"
# Aligned long-read BAM
bam=""
ref=""

SRCDIR=$( dirname "${BASH_SOURCE[0]}" )

while [[ $# -gt 0 ]]; do
    case $1 in
        -c|--chrom)
            chrom="$2"
            shift 2
            ;;
        -s|--start)
            start_pos="$2"
            shift 2
            ;;
        -e|--end)
            end_pos="$2"
            shift 2
            ;;
        -B|--buff)
            BUFF="$2"
            shift 2
            ;;
        -o|--output)
            output="$2"
            shift 2
            ;;
        -b|--bam)
            bam="$2"
            shift 2
            ;;
        -r|--ref)
            ref="$2"
            shift 2
            ;;
        -h|--help)
            echo "Debug reads spanning a TR region"
            echo "Usage: $0 [OPTIONS]"
            echo ""
            echo "Options:"
            echo "  --bam        FILE   Aligned bam file"
            echo "  --chrom      FILE   Chromosome to query"
            echo "  --start      FILE   TR start position"
            echo "  --end        FILE   TR end position"
            echo "  --ref        FILE   Reference fasta file"
            echo "  --buff       FILE   Falnk buffer size (200)"
            echo "  --output     FILE   Output files prefix (output)"
            echo "  -h, --help          Show this help message"
            exit 0
            ;;
    esac
done

# Validate required parameters
if [[ -z "$chrom" ]] || [[ -z "$start_pos" ]] || [[ -z "$end_pos" ]] || [[ -z "$bam" ]] || [[ -z "$ref" ]]; then
    echo -e "\033[1;31mError: Missing required parameters\033[0m"
    echo -e "\033[1;31mUse --help for usage information\033[0m"
    exit 1
fi

up_pos=$(expr $start_pos - $BUFF)
dn_pos=$(expr $end_pos + $BUFF)

samtools view --region-file <(echo -e "${chrom}\t${up_pos}\t${dn_pos}") \
    -O BAM ${bam} | samtools fastq > ${output}.reads.fq
awk 'NR%4==1 {printf(">%s\n", substr($0,2))} NR%4==2 {print}' ${output}.reads.fq > ${output}.reads.fa

# Extract Flanks
samtools faidx $ref ${chrom}:${up_pos}-${start_pos} | sed "s/>.*/>${chrom}:${start_pos}-${end_pos}/" > ${output}.up_flank.fa
samtools faidx $ref ${chrom}:${end_pos}-${dn_pos} | sed "s/>.*/>${chrom}:${start_pos}-${end_pos}/" > ${output}.dn_flank.fa

# Manually rename the flank fasta regions to the same name
minimap2 -x map-ont -c -k11 -w3 -n2 -m25 -s25 -p 0.5 -N 50 ${output}.up_flank.fa ${output}.reads.fa > ${output}.up_flank.paf
minimap2 -x map-ont -c -k11 -w3 -n2 -m25 -s25 -p 0.5 -N 50 ${output}.dn_flank.fa ${output}.reads.fa > ${output}.dn_flank.paf

python ${SRCDIR}/extract_between.py \
    ${output}.reads.fa \
    ${output}.up_flank.paf \
    ${output}.dn_flank.paf \
    --inserts ${output}.inserts.fa \
    --clipped ${output}.clipped.fa

python ${SRCDIR}/plot_read_quality.py \
    --max-plots 0 \
    -i ${output}.inserts.fa \
    -c ${output}.clipped.fa \
    -p ${output} ${output}.reads.fq
