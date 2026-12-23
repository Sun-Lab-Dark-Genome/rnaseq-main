# RNA-Seq Pipeline v4.2.4 --- BlueHive / Sun Lab

This document describes the **Sun Lab BlueHive workflow** for the
RNA-seq pipeline. The pipeline is distributed as an
Apptainer/Singularity container so that individual users do **not** need
to install STAR, featureCounts, R, Python packages, or other
dependencies themselves.

> **Important:** Do not modify files under
> `/scratch/ssun41/software/rnaseq-stable/` for a project-specific
> analysis.\
> Each project should have its **own project directory and its own
> `config.sh`**.

------------------------------------------------------------------------

## 1. BlueHive paths

The current Sun Lab installation uses:

``` bash
APPTAINER=/sfw/rhel9-x86_64/apptainer/1.4.1/bin/apptainer
SIF=/scratch/ssun41_lab/shared/software/rnaseq-stable/rnaseq-4.2.4.sif
INDEX_ROOT=/gpfs/fs2/scratch/ssun41_lab/shared/database/rnaseq-index
```

The reference database contains the mouse genome and repeat-consensus
databases used by the pipeline:

``` text
HG38
MM39
HG38_repb  # Repbase
MM39_repb
rep38  # HG38 Dfam
```

For mouse RNA-seq, the normal reference order is:

``` bash
REF_LIST="MM39 MM39_repb"
```

The genomic reference must come first. Reads are first mapped to the
genome; unassigned reads can then be mapped to the repeat-consensus
database.

------------------------------------------------------------------------

## 2. Important BlueHive note: login node vs compute node

Apptainer may fail on the BlueHive login node with an error similar to:

``` text
Failed to create user namespace: maximum number of user namespaces exceeded
```

This does **not** mean the RNA-seq container is broken.

Run Apptainer on a **compute node** or through a Slurm job.

Check the pipeline executables with:

``` bash
$APPTAINER exec "$SIF" which run_mapping.sh
$APPTAINER exec "$SIF" which rnsq-init.sh
```

Expected locations are under `/usr/local/bin/`.

------------------------------------------------------------------------

The v4.2.4 SIF is group-accessible through the `ssun41_lab` Unix group, so
you do not need access to the PI's personal scratch directory.

**Project setup** (`rnsq-init.sh`, `rnsq-mkrawsamplelist.sh`,
`rnsq-mksamplelist.sh`) must run on a **compute node**. When setup is
complete, exit back to the login node and submit the mapping script with
`sbatch`.

**In short:**

```text
LOGIN NODE
    |
    | srun --pty ...
    v
COMPUTE NODE
    |
    |-- rnsq-init.sh
    |-- edit/check config.sh
    |-- rnsq-mkrawsamplelist.sh
    |-- verify raw_file_list
    |-- rnsq-mksamplelist.sh
    |-- verify sample_list
    |
    | exit
    v
LOGIN NODE
    |
    |-- sbatch mapping_script.slurm
    v
SLURM COMPUTE JOB
    |
    v
RNA-seq mapping
```

# Quick start

## 3. Required BlueHive workflow: setup on compute node, submit from login node

There are **two distinct stages** when starting an RNA-seq project on BlueHive:

A typical workflow is:

```bash
# On the BlueHive login node
module load slurm/24.05.0.b1

# Request an interactive compute node
srun --pty \
    --cpus-per-task=2 \
    --mem=4G \
    --time=00:30:00 \
    bash
```

Confirm that you are on a compute node:

```bash
hostname
```

The hostname should be a compute-node hostname rather than `bluehive3`.

While on the **compute node**, enter the project using its real `/scratch` or `/gpfs` path (avoid entering through a home-directory symlink), initialize the project, check `config.sh`, and generate/verify `raw_file_list` and `sample_list`.

------------------------------------------------------------------------

## 4. Create a project directory

Every analysis should have its own project directory.

Example:

``` bash
mkdir /scratch/<username>/<project>/raw
cd /scratch/<username>/<project>
```
make sure all of your fastqs are saved in raw folder

------------------------------------------------------------------------

## 5. Set the container variables

From the project directory:

``` bash
APPTAINER=/sfw/rhel9-x86_64/apptainer/1.4.1/bin/apptainer
SIF=/scratch/ssun41_lab/shared/software/rnaseq-stable/rnaseq-4.2.4.sif
INDEX_ROOT=/gpfs/fs2/scratch/ssun41_lab/shared/database/rnaseq-index
```

These shell variables only apply to the current shell session. They can
also be placed in a project submission script.

------------------------------------------------------------------------

## 6. Initialize the project

Run `rnsq-init.sh` **from the project directory**.

Because Sun Lab scratch paths may also be exposed through a home-directory symlink, use the **physical GPFS path** rather than the shell's symlinked path. Apptainer may fail with `chdir ... no such file or directory` if `$PWD` points through `/home/<user>/ssun41_lab/...`.

First resolve the project path:

Then explicitly bind the shared lab scratch tree and set the physical project path as the container working directory:

``` bash
$APPTAINER exec \
    --pwd "$PWD" \
    --bind $PWD:$PWD \
    "$SIF" \
    rnsq-init.sh "$INDEX_ROOT"
```

For example, a project entered through a home symlink may appear as `/home/<user>/ssun41_lab/...`, while `pwd -P` resolves it to the usable physical path `/gpfs/fs2/scratch/ssun41_lab/...`.

This creates the project-local analysis directories and copies a new
`config.sh` into the current project.

The project's `config.sh` belongs to that project. Do **not** put
project-specific settings into the central software directory.

------------------------------------------------------------------------

## 7. Check `config.sh`

For a mouse project, the important lines should look similar to:

``` bash
INDEX_ROOT="/gpfs/fs2/scratch/ssun41_lab/shared/database/rnaseq-index"
DATA_ROOT="/full/path/to/your/project"
OUT_ROOT="$DATA_ROOT"

REF_LIST="MM39 MM39_repb"
```

Check them with:

``` bash
grep -E '^(INDEX_ROOT|DATA_ROOT|OUT_ROOT|REF_LIST)=' config.sh
```

Edit `config.sh` with `nano`, `vim` or `emacs` if needed.

### Important config options

`INDEX_ROOT`
:   Location of the shared STAR/reference databases.

`DATA_ROOT`
:   Project/data directory. The raw reads are expected under
    `$DATA_ROOT/raw`.

`OUT_ROOT`
:   Output location. Normally leave this as `$DATA_ROOT`.

`REF_LIST`
:   References used for sequential mapping. For mouse:

``` bash
REF_LIST="MM39 MM39_repb"
```

`STRAND`
:   Library strandedness. The pipeline follows featureCounts
    conventions:

``` text
0 = unstranded
1 = stranded
2 = reversely stranded
```

Leave `STRAND` commented out if you want the pipeline to autodetect it.

`SKIP_QC`
:   When defined, fastp trimming/QC is skipped. Unset it if trimming
    with fastp is desired.

`KEEP_SAM`, `KEEP_ASSIGNED_SAM`
:   Uncomment if BAM/alignment files should be retained.

`KEEP_READ_ASSIGNMENT`
:   Uncomment to keep read-assignment information.

`RUN_SQUIRE`
:   Enables SQuIRE repeat-element quantification for genomic references that contain a `squire/` reference directory. In v4.2.4, set:

``` bash
RUN_SQUIRE=1
```

    SQuIRE 0.9.9.92 is installed in the v4.2.4 container. When enabled for MM38, STAR retains up to 100 multimapping alignments and SQuIRE Count generates locus- and subfamily-level TE counts. Leave this option disabled for the standard non-SQuIRE workflow.

------------------------------------------------------------------------

## 8. Generate `raw_file_list`

From the project directory ```cd /scratch/<username>/<project>```:

``` bash
$APPTAINER exec \
    --pwd "$PWD" \
    --bind "$PWD:$PWD" \
    "$SIF" \
    rnsq-mkrawsamplelist.sh
```

Then inspect it:

``` bash
head -30 raw_file_list
```

The file has three tab-separated columns:

``` text
#file    read    sample
/path/sample_R1.fastq.gz    R1    sample
/path/sample_R2.fastq.gz    R2    sample
```

**Always inspect `raw_file_list` before running the pipeline.**

A useful pairing check is:

``` bash
grep -v '^#' raw_file_list | \
awk '{count[$3 FS $2]++} END {
    for (x in count) print x, count[x]
}' | sort
```

For ordinary paired-end data, each sample should have the expected R1
and R2 entries.

------------------------------------------------------------------------

## 10. Generate `sample_list`

After verifying `raw_file_list`:

``` bash
$APPTAINER exec \
    --pwd "$PWD" \
    --bind "$PWD:$PWD" \
    "$SIF" \
    rnsq-mksamplelist.sh
```

Check it:

``` bash
cat sample_list
```

`sample_list` contains one short sample name per line.

If `sample_list` already exists, the script intentionally does not
overwrite it. Delete or rename the old file first if you intentionally
want to regenerate it.


------------------------------------------------------------------------

# Running the pipeline back on login node, but the script can be generated on either nodes

## 11. Test one sample first

Before submitting the entire dataset, test a single sample.

For example:

``` bash
SAMPLE=10_M0_Female
```

Create a Slurm script such as `test_10_M0_Female.sh`:

``` bash
#!/bin/bash
#SBATCH --job-name=RNAseq_test
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=5
#SBATCH --mem=50G
#SBATCH --time=12:00:00
#SBATCH --output=RNAseq_test.%j.out
#SBATCH --error=RNAseq_test.%j.err

set -euo pipefail

PROJECT=/full/path/to/project
APPTAINER=/sfw/rhel9-x86_64/apptainer/1.4.1/bin/apptainer
SIF=/scratch/ssun41_lab/shared/software/rnaseq-stable/rnaseq-4.2.4.sif

cd "$PROJECT"

export TMPDIR=/scratch/ssun41/tmp
mkdir -p "$TMPDIR"

$APPTAINER exec \
    --pwd "$PROJECT" \
    --bind "$PROJECT:$PROJECT" \
    --bind /gpfs/fs2/scratch/ssun41_lab:/gpfs/fs2/scratch/ssun41_lab \
    --bind "$TMPDIR:$TMPDIR" \
    "$SIF" \
    run_mapping.sh 10_M0_Female
```

`run_mapping.sh` in v4.2.4 uses `${SLURM_CPUS_PER_TASK:-5}`. Inside a Slurm job it therefore uses the requested CPUs per task; outside Slurm it defaults to 5 threads.

After setup is complete, `exit` the compute node to return to the **login node**, then submit the prepared Slurm script:

``` bash
cd /full/path/to/project
module load slurm/24.05.0
sbatch test_10_M0_Female.sh
```

The login node is generally the simplest place from which to submit
jobs.

------------------------------------------------------------------------

## 12. Monitor the job

Check the queue:

``` bash
squeue -u $USER
```

Common states include:

``` text
PD = pending
R  = running
```

A pending job showing `(Resources)` means the scheduler is waiting for
suitable resources. It is not a pipeline error.

After the job starts, inspect the Slurm logs:

``` bash
tail -f RNAseq_test.<JOBID>.out
```

and:

``` bash
tail -f RNAseq_test.<JOBID>.err
```

The pipeline also writes sample-specific information under:

``` text
debug/
mapping/
```

------------------------------------------------------------------------

## 13. Run all samples with a Slurm array

Once one sample has completed successfully, use an array job.

Create `mapping_script.slurm`:

``` bash
#!/bin/bash
#SBATCH --job-name=RNAseq
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=5
#SBATCH --mem=50G
#SBATCH --time=12:00:00
#SBATCH --output=RNAseq.%A_%a.out
#SBATCH --error=RNAseq.%A_%a.err

set -euo pipefail

PROJECT=/full/path/to/project
APPTAINER=/sfw/rhel9-x86_64/apptainer/1.4.1/bin/apptainer
SIF=/scratch/ssun41_lab/shared/software/rnaseq-stable/rnaseq-4.2.4.sif


sample=$(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR==n {print; exit}' sample_list)

echo "Running sample: $sample"

## set a temporary working directory for each sample so intermediate alignment files don't collide
export TMPDIR=“${PROJECT}/TMP_${sample}”
mkdir -p “$TMPDIR”

cd "$PROJECT"

$APPTAINER exec \
    --pwd "$PROJECT" \
    --bind "$PROJECT:$PROJECT" \
    --bind /gpfs/fs2/scratch/ssun41_lab:/gpfs/fs2/scratch/ssun41_lab \
    --bind "$TMPDIR:$TMPDIR" \
    "$SIF" \
    run_mapping.sh "$sample"
```

Determine the number of samples:

``` bash
N=$(awk 'NF' sample_list | wc -l)
echo "$N"
```

Submit:

``` bash
sbatch --array=1-${N} mapping_script.slurm
```

Monitor:

``` bash
squeue -u $USER
```

------------------------------------------------------------------------

# What the mapping pipeline does

For the normal mouse configuration:

``` bash
REF_LIST="MM39 MM39_repb"
```

the workflow is conceptually:

``` text
FASTQ
  |
  v
optional fastp QC/trimming
  |
  v
STAR -> MM39
  |
  +--> gene counts
  |
  +--> genomic repeat counts
  |
  v
unassigned reads
  |
  v
STAR -> MM39_repb / MM39_dfam
  |
  v
repeat-consensus counts
```

The pipeline uses STAR for alignment and featureCounts for
assignment/counting.

For the main genomic database, STAR uses splice-aware mapping. For
databases whose names contain `repb`, splicing is disabled for the
consensus-repeat mapping step.

------------------------------------------------------------------------

# Reference databases

## 14. Mouse references

The current mouse workflow uses:

``` text
Genome:      GRCm39
Annotation:  GENCODE M39
Repeats:     Dfam 3.5 / RepBase MM39 31.11
```

The shared BlueHive index root is:

``` text
/gpfs/fs2/scratch/ssun41_lab/shared/database/rnaseq-index
```

The main directories are:

``` text
HG38/
MM39/
MM39_dfam/
HG38_repb/
MM39_repb/
REPROD_build/
scripts/
```

Use `MM39_repb` as the repeat-consensus database with `MM39` (and `MM39_dfam`
 is the Dfam 3.5 counterpart). Only databases containing a
`STAR/` directory can be used in `REF_LIST`.

### MM38

The MM38 directory contains the genomic reference and annotations,
including:

``` text
sequence.fa
genes.gtf
annot.tsv
annot_exon.tsv
rm.saf
exon-intron.saf
STAR/
```

The STAR genomic index was generated using:

``` bash
STAR \
    --runMode genomeGenerate \
    --runThreadN 20 \
    --genomeDir STAR \
    --genomeFastaFiles sequence.fa \
    --sjdbGTFfile genes.gtf \
    --sjdbOverhang 260
```

### SQuIRE reference for MM39

RNA-seq v4.2.4 adds optional SQuIRE 0.9.9.92 support. The validated MM39 reference layout is:

``` text
MM38/
├── squire_fetch/
│   ├── mm39.chromFa/
│   ├── mm39_chromInfo.txt
│   └── mm39_rmsk.txt
└── squire/
    ├── mm39_all.bed
    ├── mm39_all_copies.txt
    └── locus_list
```

The pipeline calls SQuIRE Count with:

``` text
-c <INDEX_ROOT>/<DB>/squire
-f <INDEX_ROOT>/<DB>/squire_fetch
```

The `locus_list` contains one entry for each locus in `mm39_all.bed`; for the current MM39 build both contain 3,780,784 rows.

> **Status:** The SQuIRE installation, reference build, and v4.2.4 container configuration have been verified on BlueHive. Full FASTQ → STAR → SQuIRE Count → joined-count end-to-end sample validation is the next validation step. Until that test passes, v4.2.3 remains available as the non-SQuIRE fallback.

### MM39_repb / MM39_Dfam

`MM39_repb` contains RepBase mouse repeat consensus sequences and its STAR
index. `MM39_dfam` contains Dfam mouse repeat consensus sequences and its STAR index

The repeat-consensus STAR index is generated using:

``` bash
STAR \
    --runThreadN 20 \
    --runMode genomeGenerate \
    --genomeDir STAR \
    --genomeFastaFiles sequence.fa \
    --genomeSAindexNbases 9 \
    --genomeChrBinNbits 12
```

Because the repeat-consensus database is much smaller than the mouse
genome, its STAR index can build very quickly.

------------------------------------------------------------------------

# Outputs

## 15. Project directories

Important directories created/used by the pipeline include:

``` text
aux/
debug/
FX/
mapping/
CT/
```

`raw/`
:   Original FASTQ/FASTA input.

`FX/`
:   Prepared/merged read files used by the mapping workflow.

`mapping/`
:   Per-sample mapping intermediates and counts.

`debug/`
:   Pipeline stdout/stderr/log information.

`CT/`
:   Joined count tables generated during downstream processing.

------------------------------------------------------------------------

## 16. Join counts after mapping

After **all sample-level mapping/counting jobs have completed successfully**, run the count-joining step from the **project root directory** (not from `mapping/` or `debug/`).

Because `rnsq-join_counts.sh` is provided inside the v4.2.4 SIF, run this step on a **compute node**.

First enter the project directory and confirm the expected project files/directories are present:

```bash
cd /full/path/to/project

cat sample_list
ls mapping/
```

With `APPTAINER` and `SIF` set as in section 5, join the counts:

```bash
$APPTAINER exec \
    --pwd "$PWD" \
    --bind "$PWD:$PWD" \
    --bind /gpfs/fs2/scratch/ssun41_lab:/gpfs/fs2/scratch/ssun41_lab \
    "$SIF" \
    rnsq-join_counts.sh
```

The script collects the sample-level count outputs and generates the joined project-level count matrices under:

```text
CT/
```

Before downstream analysis, inspect the resulting files:

```bash
ls -lh CT/
```

Typical outputs include gene counts, genomic repeat counts, repeat-consensus counts, and combined count tables. When `RUN_SQUIRE=1` was used successfully for the mapped samples, the join step also generates SQuIRE locus- and subfamily-level matrices (including `CT/squire_te.tsv` and `CT/squire_subf.tsv`).

The v4.2.4 join code uses `nrow(subfamily_data)` when initializing the SQuIRE subfamily matrix. If the join step reports that a database-specific `jct` file is unavailable and skips MM39, check the upstream per-sample MM39 count outputs before rerunning mapping; that warning indicates a required joined/intermediate count input is missing rather than, by itself, a SQuIRE installation failure.

> **Important:** Run this step only after the expected samples have finished mapping successfully. Compare `sample_list` with the completed sample outputs under `mapping/` before joining counts.

------------------------------------------------------------------------

## Confirmed BlueHive TMPDIR requirement

The end-to-end BlueHive test identified one cluster-specific issue: Slurm can assign a node-local temporary directory such as `/local_scratch/<JOBID>`, which may not be visible inside the Apptainer container. If inherited as `TMPDIR`, GNU `sort` can fail with:

```text
sort: cannot create temporary file in '/local_scratch/<JOBID>': No such file or directory
```

The validated Sun Lab solution is:

```bash
export TMPDIR=/scratch/ssun41/tmp
mkdir -p "$TMPDIR"
```

and to include this bind in `apptainer exec`:

```bash
--bind "$TMPDIR:$TMPDIR"
```

This configuration was successfully validated using 100,000 paired reads from `10_M0_Female` through the complete mouse `MM38 -> REPROD` (now `MM39 -> MM39_repb`) workflow.

------------------------------------------------------------------------

# Troubleshooting

## Apptainer command not found

Do **not** attempt to install Apptainer with the operating-system
package manager.

Use:

``` bash
APPTAINER=/sfw/rhel9-x86_64/apptainer/1.4.1/bin/apptainer
```

or, where available:

``` bash
module load apptainer/1.4.1
```

------------------------------------------------------------------------

## Apptainer fails to set the project working directory

If Apptainer reports an error similar to:

``` text
FATAL: failed to set working directory:
chdir /home/<user>/ssun41_lab/...: no such file or directory
```

the project was likely entered through a home-directory symlink. Resolve and use the physical path:

``` bash
PROJECT=$(pwd -P)

$APPTAINER exec \
    --bind /gpfs/fs2/scratch/ssun41_lab:/gpfs/fs2/scratch/ssun41_lab \
    --pwd "$PROJECT" \
    "$SIF" \
    rnsq-init.sh "$INDEX_ROOT"
```

Use this same physical-path pattern for other Apptainer commands in the project when needed.

A related symptom is `rnsq-init.sh` failing with
`mkdir: cannot create directory '/aux': Read-only file system`. It means
the project directory was not bound or set as `--pwd` inside the container;
use `--pwd "$PWD" --bind "$PWD:$PWD"` as in section 6.

------------------------------------------------------------------------

## R2 files are incorrectly labeled R1

Use the current Sun Lab v4.2.4 container. The BlueHive version contains
the updated `rnsq-mkrawsamplelist.sh` R1/R2 detection and sample-name
parsing.

After generating `raw_file_list`, always verify it:

``` bash
head -30 raw_file_list
```

------------------------------------------------------------------------

## Mapping fails

First inspect:

``` bash
ls -lh debug/
cat debug/<sample>.err
cat debug/<sample>.log
```

Also inspect the Slurm `.out` and `.err` files.

The mapping script uses strict Bash error handling
(`set -euo pipefail`), so it exits when a command fails rather than
silently continuing.

------------------------------------------------------------------------

# Methods summary

For the v4.2.x workflow, reads can optionally be trimmed and quality
checked using fastp. Reads are mapped to the genome with STAR using
known splice sites from GENCODE annotation and assigned to genes and
repeat elements using featureCounts from the Subread package. Unassigned
reads are subsequently mapped to Dfam consensus sequences. Counts from
genomic Dfam annotations and Dfam consensus sequences can then be
combined.

The reference versions documented for this pipeline are:

``` text
Human: hg38.p14 / GENCODE release 44 / Dfam 3.8
Mouse: GRCm39 / GENCODE release M39 / RepBase 31.11 / Dfam 3.5
```

------------------------------------------------------------------------

# Rules for Sun Lab users

1.  **Do not edit the central SIF or central pipeline installation for
    individual projects.**
2.  **Create a separate project directory for every analysis.**
3.  Run `rnsq-init.sh` in that project directory to create its own
    `config.sh`.
4.  Keep raw reads under the project's `raw/` directory.
5.  Verify `raw_file_list` and `sample_list` before mapping.
6.  Test one sample before submitting a large array.
7.  Run computationally intensive work through Slurm.
8.  Keep the main genome first in `REF_LIST`.
9.  Report problems with the project path, sample name, Slurm job ID,
    and relevant `debug/*.err` / `debug/*.log` files.

------------------------------------------------------------------------

# Software

The BlueHive container is:

``` text
/scratch/ssun41_lab/shared/software/rnaseq-stable/rnaseq-4.2.4.sif
```

Core components include:

-   STAR 2.7.10b
-   featureCounts / Subread
-   fastp
-   samtools
-   Picard
-   Python 3 with Biopython/pysam
-   R/Bioconductor packages used by the downstream pipeline
-   SQuIRE 0.9.9.92 with an isolated Python 2.7 environment and compatible legacy tools

The container is the supported Sun Lab execution environment. Users
should not need to install these dependencies separately.


------------------------------------------------------------------------

## Rebuilding v4.2.4

The repository includes the reproducible BlueHive build context for v4.2.4:

``` text
rnaseq-4.2.4.def
build_4.2.4.slurm
SQuIRE/
```

The shared `.sif` binary itself is not stored in GitHub. On BlueHive, build it with the provided Slurm script from a working copy containing the build context. The resulting shared image is:

``` text
/scratch/ssun41_lab/shared/software/rnaseq-stable/rnaseq-4.2.4.sif
```


## Validation status

RNA-Seq Pipeline v4.2.3 was validated end-to-end on BlueHive with a paired-end mouse subset. The test confirmed project initialization, project-local `config.sh`, corrected R1/R2 parsing, `MM38 -> REPROD` mapping, strand autodetection, counting, and the explicit `TMPDIR` workaround.

For v4.2.4, the container build has been verified on BlueHive with SQuIRE 0.9.9.92, Slurm-aware threading (`NT=${SLURM_CPUS_PER_TASK:-5}`), the corrected `squire_fetch` path, the MM38 SQuIRE reference, and the SQuIRE subfamily join fix. End-to-end testing on a small set of RNA-seq samples is still in progress.



# Building the MM39 (GRCm39) reference files

Run everything from the MM39 directory on the cluster. `HELPERS` below is the path to `build_helper_scripts/`:

```bash
HELPERS=/scratch/ssun41_lab/shared/software/rnaseq-stable/rnaseq-github/contrib/build_helper_scripts
cd /scratch/ssun41_lab/shared/database/rnaseq-index/MM39
```

## Final files

| File | Made by | Needs |
|---|---|---|
| `genes.gtf` | download (step 1) | - |
| `sequence.fa` | download (step 1) | - |
| `annot.tsv` | `extract_annotation.py` | `genes.gtf` |
| `annot_exon.tsv` | `extract_exon_annotation.py` | `genes.gtf` |
| `exon-intron.saf` | `exon-intron-annotation.py` | `genes.gtf` (read from the current directory) |
| `STAR/` | STAR `genomeGenerate` | `sequence.fa`, `genes.gtf` |
| `squire/` | SQuIRE (step 6) | UCSC mm39 |

## 1. Download the genome and annotation

Use the GENCODE mouse annotation. Replace `M3X` with the release you want (check https://www.gencodegenes.org/mouse/releases.html).

```bash
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M3X/gencode.vM3X.primary_assembly.annotation.gtf.gz
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M3X/GRCm39.primary_assembly.genome.fa.gz
gunzip *.gz
mv gencode.vM3X.primary_assembly.annotation.gtf genes.gtf
mv GRCm39.primary_assembly.genome.fa sequence.fa
```

Why GENCODE and not RefSeq (`GCF_..._genomic.gtf`): the RefSeq GTF has no `exon_id`, and `extract_exon_annotation.py` skips lines without one, so `annot_exon.tsv` would come out empty. RefSeq also uses `NC_...` contig names.

Check that the contig names in the GTF and FASTA match. GENCODE uses `chr1`, `chr2`, ...:

```bash
cut -f1 genes.gtf | grep -v '^#' | sort -u | head
grep '>' sequence.fa | head
```

## 2. Rename contigs (only if the names don't match)

Skip this step if both files use `chr` names. If the GTF uses different names, such as RefSeq accessions, rename them to UCSC names. The script takes two arguments, the alias file and then the GTF:

```bash
wget https://hgdownload.soe.ucsc.edu/goldenPath/mm39/bigZips/mm39.chromAlias.txt
python3 $HELPERS/annotation_rename_contigs.py mm39.chromAlias.txt genes_orig.gtf > genes.gtf
```

The script raises a `KeyError` if the GTF has a contig that is not in the alias file.

## 3. Gene annotation: `annot.tsv`

**Annotation required:** the GENCODE GTF as `genes.gtf` (must contain `gene` lines with `gene_id`, `gene_name` and `gene_type`).

```bash
python3 $HELPERS/extract_annotation.py genes.gtf > annot.tsv
```

The `ensembl.gene.id`, `length`, `description`, `entrez.gene.id`, `uniprot.id` and `go.gene.id` columns are left as `NA`.

Optional: fill them in with R (needs biomaRt, org.Mm.eg.db, org.Hs.eg.db and internet access). It reads and overwrites `annot.tsv` in the current directory:

```bash
Rscript $HELPERS/append-annot.R
```

## 4. Exon annotation: `annot_exon.tsv`

**Annotation required:** the GENCODE GTF as `genes.gtf` (exon lines must have `gene_id` and `exon_id`). Pass `genes.gtf` explicitly. If the GTF is missing, empty 
or lacks `exon_id` (e.g. RefSeq), the output is just the header line. The RefSeq GTF also breaks the attribute parsing.

```bash
python3 $HELPERS/extract_exon_annotation.py genes.gtf > annot_exon.tsv
```

## 5. Exon-intron junction SAF: `exon-intron.saf`

**Annotation required:** the GENCODE GTF as `genes.gtf` in the current directory (it needs `transcript` and `exon` lines with `transcript_id` and `exon_number`).

The script takes no arguments and reads `genes.gtf` from the current directory. Submit it with `build_exon_intron.sh` (copied from MM38 with the paths changed), or run it directly:

```bash
python3 $HELPERS/exon-intron-annotation.py > exon-intron.saf
```

It needs about 32 GB of memory.

## 6. STAR index: `STAR/`

**Annotation required:** the GENCODE GTF as `genes.gtf` plus the matching GRCm39 FASTA as `sequence.fa`. The contig names in both must match.

Submit `build_STAR_MM39.sh` (copied from `MM38/build_STAR_MM38.sh` with `MM38` changed to `MM39`):

```bash
sbatch build_STAR_MM39.sh
```

It runs `STAR --runMode genomeGenerate --genomeDir STAR --genomeFastaFiles sequence.fa --sjdbGTFfile genes.gtf --sjdbOverhang 260` with 20 threads, 50 GB of memory and a 4 hour limit. `--sjdbOverhang 260` should be the read length minus 1. Change it if your reads are a different length.

## 7. SQuIRE files: `squire/`

These are not made by the helper scripts. They come from the `squire` tool inside the `rnaseq-4.2.3.sif` container.

```bash
squire Fetch -b mm39 -f squire_fetch -c -r -g -x -p 8 -v
```

In the MM38 build this failed once because `genePredToGtf` was not installed. Make sure it is available, then run `squire Clean`. I haven't confirmed that `squire Clean` produces `mm39_all.bed`, `mm39_all_copies.txt` and `locus_list`, so check the SQuIRE docs and the MM38 SQuIRE log.

## Checks

```bash
head -3 annot.tsv annot_exon.tsv exon-intron.saf
wc -l annot.tsv annot_exon.tsv exon-intron.saf
head STAR/chrName.txt
```

The `chr` names in `annot_exon.tsv`, `exon-intron.saf` and `STAR/chrName.txt` should be the same.
