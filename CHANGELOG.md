# v4

### v 4.2.3
* fix writing of tercile phenotypes

### v 4.2.2
* fix bug #16: wrong matrix was written to the TPM file

### v 4.2.1
* fix mutation read counting bug related to change in featureCounts output format

### v 4.2.0
* use fastp for adapter trimming

### v 4.1.0
* use strand for SQuIRE according to its documentaion
* update third party software
* fix bug leading to wrong aggregation of SQuIRE counts
* update contrib code/documentation for iris
* use `openxlsx` instead of `xlsx` in R
* update Dockerfile to build from a newer version of Debian

### v 4.0.5
* remove check for unmapped reads when determine if BAM is PE/SE before conversion to FASTQ, this allows for uBAMs as input
* fix bug leading to wrong aggregation of SQuIRE counts

### v 4.0.4
* add top 20 gene labels to volcano plot
* correctly exit DE analysis if there are no counts for repeat elements

### v 4.0.3
* fixes for analysis without the repeat annotation
* detect some malformed lines in SNP_${database}.txt

### v 4.0.2
* allow BAM files as input
* fix and error in run_heatmap.R where the `-S` option was ignored 

### v 4.0.1
* fix error in run_heatmap.R when there is only one column in the custom gene list

## v 4.0.0

* add command line options to DE workflow
* add heatmaps/volcano plots to the DE analysis workflow
* implement heatmaps for custom gene sets
* add the `check_mapping_status.sh` script to check which samples failed mapping
* modify the format of the read counts files - breaks compatibility
* modify file hierarchy - breaks compatibility with v3
* add QC code for dsDNA contamination using exon-intron junctions and reads assigned on the wrong strand
* add (optional) SQuIRE pipeline to the workflow
* do strand autodetection using all reads
* add sample module files for Juno

# v3

### v 3.2.2
* optionally keep log of read assignment
* keep alignments as BAM instead of gzipped SAM
* output progress logs to a separate .log file instead of .err
* fix mapping stats postprocessing when sample names have underscore

### v 3.2.1
* update Dockerfile to use a newer Debian release and a new pysam module
* fix example LSF script in README
* make gene symbol search case insensitive for neoantigen expression

## v 3.2.0
* add code for neoantigen read profiling
* set DATA_ROOT and INDEX_ROOT (if provided) in `config.sh` during initialization

### v 3.1.1
Start of the changelog
