mkdir -p reads

cat all_reads.txt | while read in_qdpi
do
    oname=reads/$(basename ${in_qdpi})   
    bedtools subtract -A -a ${in_qdpi} \
        -b ../annotations/reference_files/hprc.ARD.bed.gz \
    | bedtools subtract -A -a /dev/stdin \
        -b ../annotations/reference_files/grch38.segdup.bed.gz \
    | grep -vw chrX | grep -vw chrY | bgzip > ${oname}
done
