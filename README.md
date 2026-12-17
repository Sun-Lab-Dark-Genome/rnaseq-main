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
MM38
MM39 (raw files only, STAR index not yet built)
REPROD35
REPROD38
```

For mouse RNA-seq, the normal reference order is:

``` bash
REF_LIST="MM38 REPROD38"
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

If you are already on a compute node, the BlueHive Apptainer executable
is:

``` bash
/sfw/rhel9-x86_64/apptainer/1.4.1/bin/apptainer
```

You can test it with:

``` bash
/sfw/rhel9-x86_64/apptainer/1.4.1/bin/apptainer --version
```

The pipeline executables can be checked with:

``` bash
$APPTAINER exec "$SIF" which run_mapping.sh
$APPTAINER exec "$SIF" which rnsq-init.sh
```

Expected locations are under `/usr/local/bin/`.

------------------------------------------------------------------------

## Shared lab installation

The current v4.2.4 SIF is stored in the Sun Lab shared scratch space:

```text
/scratch/ssun41_lab/shared/software/rnaseq-stable/rnaseq-4.2.4.sif
```

This location is group-accessible through the `ssun41_lab` Unix group, so lab members do not need access to the PI's personal scratch directory.

> **Important:** Apptainer execution should still be performed on a BlueHive compute node or through Slurm. Running the SIF on a login node such as `bluehive3` can produce `Failed to create user namespace: maximum number of user namespaces exceeded`, which is a login-node restriction rather than a SIF permission problem.

1. **Project setup must be performed on a compute node.** Apptainer execution is restricted on the BlueHive login node and may fail with a user-namespace error. This includes running commands such as `rnsq-init.sh`, `rnsq-mkrawsamplelist.sh`, and `rnsq-mksamplelist.sh`.

2. **After project setup is complete, leave the interactive compute node and return to the login node before submitting the Slurm mapping script with `sbatch`.**

------------------------------------------------------------------------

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

REF_LIST="MM38 REPROD38"
```

Check them with:

``` bash
grep -E '^(INDEX_ROOT|DATA_ROOT|OUT_ROOT|REF_LIST)=' config.sh
```

If you need to customized any thing, use 

``` bash  
nano, vim, Emacs
```
to edit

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
REF_LIST="MM38 REPROD38"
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

Submit from a BlueHive node where Slurm commands are available:

## NOTE - After setup is complete exit the compute node:

```bash
exit
```

This returns you to the **login node**. Then go back to the project directory and submit the prepared Slurm script:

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

For a pending job, inspect the reason:

``` bash
squeue -u $USER
```

For example:

``` text
(Resources)
```

means the scheduler is waiting for suitable resources. It does not
indicate a pipeline error.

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

cd "$PROJECT"

sample=$(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR==n {print; exit}' sample_list)

echo "Running sample: $sample"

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
------------------------------------------------------------------------

# What the mapping pipeline does

For the normal mouse configuration:

``` bash
REF_LIST="MM38 REPROD38"
```

the workflow is conceptually:

``` text
FASTQ
  |
  v
optional fastp QC/trimming
  |
  v
STAR -> MM38
  |
  +--> gene counts
  |
  +--> genomic repeat counts
  |
  v
unassigned reads
  |
  v
STAR -> REPROD38
  |
  v
repeat-consensus counts
```

The pipeline uses STAR for alignment and featureCounts for
assignment/counting.

For the main genomic database, STAR uses splice-aware mapping. For
databases whose names begin with `REP`, splicing is disabled for the
consensus-repeat mapping step.

------------------------------------------------------------------------

# Reference databases

## 14. Mouse references

The current mouse workflow uses:

``` text
Genome:      GRCm38.p6
Annotation:  GENCODE M25
Repeats:     Dfam 3.5
```

The shared BlueHive index root is:

``` text
/gpfs/fs2/scratch/ssun41_lab/shared/database/rnaseq-index
```

The main directories are:

``` text
dfam35_raw/
HG38/
MM38/
MM39/
REPROD35/
REPROD38/
REPROD_build/
scripts/
```

Use `REPROD38` as the repeat-consensus database with `MM38` and `MM39`
(`REPROD35` is the Dfam 3.5 counterpart). Only databases containing a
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

### SQuIRE reference for MM38

RNA-seq v4.2.4 adds optional SQuIRE 0.9.9.92 support. The validated MM38 reference layout is:

``` text
MM38/
├── squire_fetch/
│   ├── mm10.chromFa/
│   ├── mm10_chromInfo.txt
│   └── mm10_rmsk.txt
└── squire/
    ├── mm10_all.bed
    ├── mm10_all_copies.txt
    └── locus_list
```

The pipeline calls SQuIRE Count with:

``` text
-c <INDEX_ROOT>/<DB>/squire
-f <INDEX_ROOT>/<DB>/squire_fetch
```

The `locus_list` contains one entry for each locus in `mm10_all.bed`; for the current MM38 build both contain 3,733,813 rows.

> **Status:** The SQuIRE installation, reference build, and v4.2.4 container configuration have been verified on BlueHive. Full FASTQ → STAR → SQuIRE Count → joined-count end-to-end sample validation is the next validation step. Until that test passes, v4.2.3 remains available as the non-SQuIRE fallback.

### REPROD35 / REPROD38

`REPROD35` and `REPROD38` contain Dfam mouse repeat consensus sequences and its STAR
index.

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

Set the BlueHive container variables:

```bash
APPTAINER=/sfw/rhel9-x86_64/apptainer/1.4.1/bin/apptainer
SIF=/scratch/ssun41_lab/shared/software/rnaseq-stable/rnaseq-4.2.4.sif
```

Then join the counts:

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

The v4.2.4 join code uses `nrow(subfamily_data)` when initializing the SQuIRE subfamily matrix. If the join step reports that a database-specific `jct` file is unavailable and skips MM38, check the upstream per-sample MM38 count outputs before rerunning mapping; that warning indicates a required joined/intermediate count input is missing rather than, by itself, a SQuIRE installation failure.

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

This configuration was successfully validated using 100,000 paired reads from `10_M0_Female` through the complete mouse `MM38 -> REPROD` (now `MM38 -> REPROD38`) workflow.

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

## User namespace error

If you see:

``` text
Failed to create user namespace
```

you are probably trying to execute the container on a login node where
Apptainer execution is restricted.

Run it on a compute node or submit the operation through Slurm.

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

------------------------------------------------------------------------

## `rnsq-init.sh` tries to create `/aux`, `/debug`, etc.

If you see errors such as:

``` text
mkdir: cannot create directory '/aux': Read-only file system
```

the project working directory was not mounted/set correctly inside the
container.

Use:

``` bash
$APPTAINER exec \
    --pwd "$PWD" \
    --bind "$PWD:$PWD" \
    "$SIF" \
    rnsq-init.sh "$INDEX_ROOT"
```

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

## Job is pending with `(Resources)`

This is a Slurm scheduling state, not a pipeline failure. The requested
CPU/memory combination is waiting for an available node.

Check:

``` bash
squeue -u $USER
```

and wait for the state to change from `PD` to `R`.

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
Mouse: GRCm38.p6 / GENCODE release M25 / Dfam 3.5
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
