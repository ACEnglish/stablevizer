set -euo pipefail

mkdir -p reads_filter2

all_reads=no_segdupard_reads_mincovdrop_noHPcov_noUP.txt
for sample in SMHT001 SMHT004 SMHT005 SMHT006 SMHT007 SMHT008 SMHT009 SMHT012 SMHT015 SMHT016 SMHT017 SMHT018 SMHT020 SMHT022 SMHT023 SMHT024 SMHT027 SMHT028 SMHT029 SMHT031 SMHT035 SMHT039 SMHT040 SMHT042 SMHT043
do
    grep -w ${sample} ${all_reads}  | while read in_qdpi
    do
        oname=reads_filter2/$(basename ${in_qdpi})   
        bedtools subtract -A -a ${in_qdpi} \
            -b cnv_results/${sample}.regions.bed.gz \
        | awk '$4 != 0' | bgzip > ${oname}
    done
done
