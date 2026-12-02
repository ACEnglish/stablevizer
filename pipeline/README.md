`all_reads.txt`

Every input bam-file

1. subtract_ard_segdup.sh
Remove the ARD and segdup loci from all_reads.txt

Then 
```
ls `pwd`/reads/*.bed.gz > no_sedupard_reads.tsv
```
To get the input ready for the next step

2. drop donor-tissues that don't have an average phased coverage of at least 30x

```
python make_donor_tissue_coverage_check.py > no_segdupard_reads_mincovdrop.txt
```

3. Copy Number 'Variant' identification
```
bash make_cnv_jobs.sh
# Then submit
```

4. Subsetting by min per-hap coverage and allele balance
For each donor-tissue, stream_qdpi.
If the locus is in the cnv regions.bed.gz, set h1 and h2 for all the coverage to '.'
If the len(h1) or len(h2) is less than 10, set the coverage for both to '.'

```
python low_coverage_high_UP_mask.py
```

5. Subtract those loci

```
# Takes reads_masked and populates reads_filter2
bash subtract_covanom_lowcov_highUP.sh
```

6. Remove allele imbalance loci
```
# reads from reads_filter2
mkdir -p reads_balanced
python calc_allele_imbalance.py
```

7. `reads_balanced` now holds everything that we can analyze, so scan
scan.py outputs germline alleles on sites that have at least the beginnings of a signal (min-bandwidth, at least 3x in a
single donor-tissue outside that bandwdith)
unstable.tsv is the full mean-shift clustering signal.

```
mkdir -p scan_results
bash make_scan_jobs.sh
# And submit
```

8. At this point, you have to build a way to go back to the QDPI. So for each donor-locus with at least one tissue
   having ≥3 out_range reads, for every tissue evaluated, pull. This is an annoying coordination between the
   reads_balanced paths and the donor-tissue information.

```
mkdir read_sequences
mkdir read_sequences/meta
mkdir read_sequences/jobs
mkdir read_sequences/logs
python second_extraction.py
```

9. Run the sequence/motif based caller

```
mkdir -p results/
bash make_call_jobs.sh
```
This does the per donor-tissue-haplotype MSA work, feeds that to the motif annotator, then selects instability scores
≥0.02.
It writes `results/${donor}.reads.tsv` and `results/${donor}.calls.tsv` where reads holds annotated reads for all the
loci. And calls holds all the locus/region (where region is a sub-region inside a locus) summary information



PIPE
====
Figure out where these pieces go in pastri
And figure out how to clean up pastri
The main thing I'm missing, I think, is a way to make the instability plots
And, of course, still missing the tree type analysis. But honestly they might not be needed

More QC
=======
read_debugging_tool
