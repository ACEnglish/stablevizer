sample_name=$1
all_files=$2

grep -w ${sample_name} ${all_files} | while read i;
do
    gunzip -c $i | cut -f1-4
done | bedtools sort | bedtools merge -c 4 -o sum 
