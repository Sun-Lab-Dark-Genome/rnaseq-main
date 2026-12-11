# RNA-Seq Pipeline v4.2.3 --- BlueHive Build & Maintenance Log

**Environment:** University of Rochester BlueHive\
**Lab deployment:** Sun Lab\
**Pipeline release:** v4.2.3\
**Purpose:** Administrative and reproducibility record for rebuilding,
validating, and maintaining the BlueHive RNA-seq container and shared
reference databases.

> This file is primarily for the pipeline maintainer. Students and
> routine users should follow `README_BlueHive_v4.2.3.md`.

------------------------------------------------------------------------

# 1. Final production locations

## Pipeline source and container

``` bash
SOFTWARE_ROOT=/scratch/ssun41/software/rnaseq-stable
SIF=/scratch/ssun41_lab/shared/software/rnaseq-stable/rnaseq-4.2.3.sif
```

A previous working container can be retained as:

``` text
rnaseq-4.2.3.sif.backup
```

## Apptainer

BlueHive Apptainer executable used during validation:

``` bash
/sfw/rhel9-x86_64/apptainer/1.4.1/bin/apptainer
```

Module form:

``` bash
module load apptainer/1.4.1
```

## Slurm

Slurm is used for compute-node execution and batch mapping jobs.

A module used during setup was:

``` bash
module load slurm/24.05.0.b1
```

Available module versions may change. If necessary:

``` bash
module avail slurm
which sbatch
```

## Shared reference root

The production reference root used by project `config.sh` files is:

``` bash
/gpfs/fs2/scratch/ssun41/database/rnaseq-index
```

The reference-building work was performed under the equivalent scratch
storage area:

``` bash
/scratch/ssun41/database/rnaseq-index
```

Confirm the currently visible path on BlueHive before rebuilding or
moving references.

Important reference directories:

``` text
MM38/
HG38/
REPROD/
REP/
```

The mouse workflow uses:

``` bash
REF_LIST="MM38 REPROD"
```

The human workflow uses:

``` bash
REF_LIST="HG38 REP"
```

The order is important: the genomic reference comes first, followed by
the repeat-consensus reference.

------------------------------------------------------------------------

# 2. Repository

BlueHive working copy:

``` bash
cd /scratch/ssun41/software/rnaseq-stable
```

Sun Lab GitHub repository:

``` text
git@github.com:ss6025/rnaseq.git
```

The original code base was derived from the Greenbaum Lab RNA-seq
repository.

Check repository state before changing the container:

``` bash
git status
git log --oneline -5
```

Project-specific `config.sh` files and project data should **never** be
committed to or stored in the central software directory.

------------------------------------------------------------------------

# 3. Container strategy

The supported BlueHive execution model is:

``` text
Git repository
      |
      v
Docker/OCI image
      |
      v
GitHub Container Registry
      |
      v
Apptainer pull
      |
      v
rnaseq-4.2.3.sif
```

This avoids installing the pipeline's software dependencies separately
for every lab member.

The production SIF is shared, while every analysis gets its own project
directory and `config.sh`.

------------------------------------------------------------------------

# 4. Docker image build

The BlueHive-specific Dockerfile is:

``` text
Dockerfile.bluehive
```

An important part of the Dockerfile is:

``` dockerfile
COPY . /opt/rnaseq
```

followed by execution of the repository installation script:

``` text
install.sh
```

Therefore, changes to pipeline scripts in the repository must be
committed/pushed and the OCI image rebuilt before they appear inside a
newly pulled SIF.

The custom container was necessary because the original historical
Docker build expected several local tarballs that were not available in
the reconstructed environment.

The BlueHive image includes the core dependencies needed for the
pipeline, including:

-   STAR
-   Subread / featureCounts
-   fastp
-   samtools
-   Picard / Java
-   Python 3
-   Biopython
-   pysam
-   R/Bioconductor dependencies used by the pipeline
-   other command-line utilities used by the scripts

STAR was validated inside the container as:

``` text
STAR 2.7.10b
```

------------------------------------------------------------------------

# 5. Container registry

The OCI image is hosted in GitHub Container Registry:

``` text
ghcr.io/ss6025/rnaseq
```

Tags used during deployment included:

``` text
4.2.3
latest
```

The package is private, so authentication may be required when pulling.

Do not put GitHub credentials or personal access tokens into this
repository or into this build log.

------------------------------------------------------------------------

# 6. Pulling a fresh SIF

Because the `latest` OCI tag may be cached by Apptainer, use a temporary
filename and clear the cache when validating a newly built image.

From the software directory:

``` bash
cd /scratch/ssun41/software/rnaseq-stable

rm -f rnaseq-4.2.3-new.sif

apptainer cache clean -f

apptainer pull rnaseq-4.2.3-new.sif \
    docker://ghcr.io/ss6025/rnaseq:latest
```

A genuinely fresh pull should show operations such as:

``` text
Fetching OCI image...
Extracting OCI image...
Creating SIF file...
```

rather than immediately reporting only that a cached SIF is being used.

Do not replace the production SIF until the new image has been tested.

------------------------------------------------------------------------

# 7. BlueHive login-node limitation

During reconstruction, Apptainer container execution on the BlueHive
login node failed because of user-namespace restrictions.

A representative failure was related to inability to create a user
namespace.

This does **not** indicate a corrupt SIF.

Container execution was successfully validated on Slurm compute nodes.

For an interactive compute allocation, use the current BlueHive Slurm
configuration. For example:

``` bash
module load slurm/24.05.0.b1

srun --pty \
    --cpus-per-task=2 \
    --mem=4G \
    --time=00:30:00 \
    bash
```

The hostname should change from a login host such as:

``` text
bluehive3
```

to a compute node such as:

``` text
bhdXXXX
```

Then:

``` bash
APPTAINER=/sfw/rhel9-x86_64/apptainer/1.4.1/bin/apptainer
```

can be used for container execution.

------------------------------------------------------------------------

# 8. Validating a newly built SIF

Before promoting a new SIF:

``` bash
cd /scratch/ssun41/software/rnaseq-stable

APPTAINER=/sfw/rhel9-x86_64/apptainer/1.4.1/bin/apptainer

$APPTAINER exec rnaseq-4.2.3-new.sif STAR --version
```

Also check core pipeline commands:

``` bash
$APPTAINER exec rnaseq-4.2.3-new.sif which run_mapping.sh
$APPTAINER exec rnaseq-4.2.3-new.sif which rnsq-init.sh
$APPTAINER exec rnaseq-4.2.3-new.sif which rnsq-mkrawsamplelist.sh
$APPTAINER exec rnaseq-4.2.3-new.sif which rnsq-mksamplelist.sh
```

To inspect a script inside the container:

``` bash
$APPTAINER exec rnaseq-4.2.3-new.sif \
    cat /usr/local/bin/rnsq-mkrawsamplelist.sh
```

After successful validation, retain the old image as a backup and
promote the new image:

``` bash
mv rnaseq-4.2.3.sif rnaseq-4.2.3.sif.backup
mv rnaseq-4.2.3-new.sif rnaseq-4.2.3.sif
```

------------------------------------------------------------------------

# 9. Project-local configuration design

A major goal of the BlueHive deployment is to keep the software
installation independent from individual analyses.

The central software directory should contain pipeline code/container
files only.

Every user creates a project directory and runs:

``` bash
$APPTAINER exec \
    --pwd "$PWD" \
    --bind "$PWD:$PWD" \
    "$SIF" \
    rnsq-init.sh "$INDEX_ROOT"
```

This creates a project-local:

``` text
config.sh
```

and the analysis subdirectories required by the pipeline.

Users then customize their own:

``` bash
INDEX_ROOT=...
DATA_ROOT=...
OUT_ROOT=...
REF_LIST=...
```

The central repository's `config.sh` is a template/source file, not the
place for project-specific paths.

------------------------------------------------------------------------

# 10. R1/R2 sample parser update

During BlueHive testing, the original raw-sample parser did not
correctly handle all FASTQ naming patterns in the test dataset.

The BlueHive `rnsq-mkrawsamplelist.sh` was updated so that it recognizes
common R1/R2 forms, including filenames containing:

``` text
_R1
_R2
```

as well as:

``` text
_R1_
_R2_
```

and preserves the intended sample name instead of truncating it at the
first underscore.

For example:

``` text
10_M0_Female_R1.fastq.gz
10_M0_Female_R2.fastq.gz
```

are represented as:

``` text
10_M0_Female    R1
10_M0_Female    R2
```

The fix was tested outside the container first and then committed to the
repository.

A commit used for this fix was:

``` text
5f2320e
```

with the commit message:

``` text
Fix R1/R2 detection and sample naming
```

After the OCI image rebuilt, a fresh SIF was pulled and the corrected
script was verified inside `/usr/local/bin/`.

------------------------------------------------------------------------

# 11. Reference database design

The pipeline expects:

``` text
INDEX_ROOT/
├── MM38/
├── HG38/
├── REPROD/
└── REP/
```

For genomic references, the pipeline expects files such as:

``` text
sequence.fa
genes.gtf
annot.tsv
annot_exon.tsv
exon-intron.saf
rm.saf
STAR/
```

Some files are optional depending on the analysis, but the central
BlueHive reference build includes the annotations needed by the standard
workflow.

The repeat-consensus databases contain:

``` text
sequence.fa
genes.gtf
annot.tsv
STAR/
```

and the Dfam preprocessing also generates genomic repeat annotation
information used for `rm.saf`.

------------------------------------------------------------------------

# 12. Mouse genomic reference --- MM38

Reference versions:

``` text
Genome:      GRCm38.p6
GENCODE:     M25
Dfam:        3.5
```

Directory:

``` bash
/scratch/ssun41/database/rnaseq-index/MM38
```

GENCODE files used for the genomic reference were downloaded and stored
as:

``` text
sequence.fa
genes.gtf
```

The GENCODE FASTA and GTF were kept as a matched pair so that contig
naming remains internally consistent.

------------------------------------------------------------------------

# 13. Building the MM38 STAR index

The first attempt to build the STAR index failed because the container's
working directory was not writable.

Representative error:

``` text
EXITING because of FATAL ERROR: could not create output file: ./Log.out
SOLUTION: check if the path ./ exists and you have permissions to write there
```

The fix was to explicitly bind the MM38 directory into the container and
work under `/work`.

Working Slurm pattern:

``` bash
#!/bin/bash
#SBATCH --job-name=STAR_MM38
#SBATCH --cpus-per-task=20
#SBATCH --mem=50G
#SBATCH --time=04:00:00
#SBATCH --output=STAR_MM38.%j.out
#SBATCH --error=STAR_MM38.%j.err

set -euo pipefail

module load apptainer/1.4.1

apptainer exec \
  --bind /scratch/ssun41/database/rnaseq-index/MM38:/work \
  /scratch/ssun41_lab/shared/software/rnaseq-stable/rnaseq-4.2.3.sif \
  bash -c '
    cd /work
    mkdir -p STAR

    STAR \
      --runMode genomeGenerate \
      --runThreadN 20 \
      --genomeDir STAR \
      --genomeFastaFiles sequence.fa \
      --sjdbGTFfile genes.gtf \
      --sjdbOverhang 260
  '
```

Validate after completion:

``` bash
ls -lh STAR/
```

Expected STAR files include entries such as:

``` text
Genome
SA
SAindex
chrLength.txt
chrName.txt
genomeParameters.txt
```

------------------------------------------------------------------------

# 14. Human genomic reference --- HG38

Reference versions documented by the pipeline:

``` text
Genome:      GRCh38/hg38.p14
GENCODE:     release 44
Dfam:        3.8
```

Directory:

``` bash
/scratch/ssun41/database/rnaseq-index/HG38
```

The genomic FASTA and GTF used during reconstruction were stored as:

``` text
sequence.fa
genes.gtf
```

The human STAR build uses the same genomic STAR parameters as MM38:

``` bash
STAR \
    --runMode genomeGenerate \
    --runThreadN 20 \
    --genomeDir STAR \
    --genomeFastaFiles sequence.fa \
    --sjdbGTFfile genes.gtf \
    --sjdbOverhang 260
```

As with MM38, explicitly bind the reference directory into the container
during index construction.

------------------------------------------------------------------------

# 15. Annotation helper scripts

Reference annotation helper scripts are under:

``` text
contrib/build_helper_scripts/
```

Important scripts include:

``` text
extract_annotation.py
extract_exon_annotation.py
exon-intron-annotation.py
annotation_rename_contigs.py
append-annot.R
extract_genes.py
pp_embl+hitsgz.py
```

Their roles include:

-   `extract_annotation.py` --- builds gene-level `annot.tsv` from GTF.
-   `extract_exon_annotation.py` --- builds exon-to-gene annotation.
-   `exon-intron-annotation.py` --- builds exon/intron-junction SAF
    annotation.
-   `pp_embl+hitsgz.py` --- processes Dfam EMBL + genomic hits and
    creates repeat-related reference files.

Do not assume command-line syntax for these scripts when rebuilding from
a future version; inspect the script or its README first because
interfaces can change.

------------------------------------------------------------------------

# 16. Dfam preprocessing

The Dfam preprocessing script takes:

``` text
EMBL file
gzipped hits file
```

and writes:

``` text
rm.saf
annot.tsv
genes.gtf
sequence.fa
```

The script is:

``` text
contrib/build_helper_scripts/pp_embl+hitsgz.py
```

Conceptually:

``` bash
python pp_embl+hitsgz.py <dfam.embl> <dfam_hits.gz>
```

The generated `sequence.fa` contains repeat consensus sequences present
in the Dfam genomic hits, and the generated `genes.gtf` provides a
simple annotation for those consensus sequences.

The generated `rm.saf` represents genomic repeat loci and is used by
featureCounts during the genomic mapping stage.

------------------------------------------------------------------------

# 17. Mouse repeat consensus database --- REPROD

Mouse repeat reference:

``` text
Dfam version: 3.5
Database name: REPROD
```

Directory:

``` bash
/scratch/ssun41/database/rnaseq-index/REPROD
```

The repeat-consensus STAR index uses different parameters from the
genomic STAR index:

``` bash
STAR \
    --runThreadN 20 \
    --runMode genomeGenerate \
    --genomeDir STAR \
    --genomeFastaFiles sequence.fa \
    --genomeSAindexNbases 9 \
    --genomeChrBinNbits 12
```

No genomic GTF is supplied to STAR for this consensus index.

Because the repeat-consensus FASTA is much smaller than a mammalian
genome, this index can build very quickly. A short build time is
therefore expected and is not by itself evidence of a failed build.

Validate:

``` bash
ls -lh STAR/
```

and inspect the Slurm `.out` and `.err` files.

------------------------------------------------------------------------

# 18. Human repeat consensus database --- REP

Human repeat reference:

``` text
Dfam version: 3.8
Database name: REP
```

The expected STAR construction parameters are the same as REPROD:

``` bash
STAR \
    --runThreadN 20 \
    --runMode genomeGenerate \
    --genomeDir STAR \
    --genomeFastaFiles sequence.fa \
    --genomeSAindexNbases 9 \
    --genomeChrBinNbits 12
```

The normal human project configuration is:

``` bash
REF_LIST="HG38 REP"
```

------------------------------------------------------------------------

# 19. Pipeline mapping logic

`run_mapping.sh` currently uses:

``` bash
NT=5
```

so routine mapping jobs should request at least five CPUs.

The STAR database is selected as:

``` text
${INDEX_ROOT}/${DB}/STAR
```

For databases whose names begin with `REP`, the pipeline disables
splicing for repeat-consensus mapping.

For the genomic database, the pipeline uses two-pass STAR mapping.

Conceptually:

``` text
FASTQ
  |
  v
MM38 or HG38
  |
  +--> featureCounts: genes
  |
  +--> featureCounts: genomic repeats
  |
  v
unassigned reads
  |
  v
REPROD or REP
  |
  v
repeat-consensus counts
```

This is why the order in `REF_LIST` must be:

``` text
genome first
repeat consensus second
```

------------------------------------------------------------------------

# 20. BlueHive one-sample validation

Before running a full dataset, the reconstructed pipeline was tested
with a single real mouse RNA-seq sample.

The project used a project-local `config.sh` and:

``` bash
REF_LIST="MM38 REPROD"
```

The test was submitted through Slurm rather than running STAR directly
on the login node.

A representative test script is:

``` bash
#!/bin/bash
#SBATCH --job-name=RNAseq_test
#SBATCH --cpus-per-task=5
#SBATCH --mem=40G
#SBATCH --time=08:00:00
#SBATCH --output=test_sample.%j.out
#SBATCH --error=test_sample.%j.err

set -euo pipefail

APPTAINER=/sfw/rhel9-x86_64/apptainer/1.4.1/bin/apptainer
SIF=/scratch/ssun41_lab/shared/software/rnaseq-stable/rnaseq-4.2.3.sif
PROJECT=/full/path/to/project
INDEX=/gpfs/fs2/scratch/ssun41/database/rnaseq-index

cd "$PROJECT"

"$APPTAINER" exec \
    --pwd "$PROJECT" \
    --bind "$PROJECT:$PROJECT" \
    --bind "$INDEX:$INDEX" \
    "$SIF" \
    run_mapping.sh <sample>
```

A job in:

``` text
PD (Resources)
```

was simply waiting for an available node. Once resources became
available, the test entered the running state normally.

------------------------------------------------------------------------

# Confirmed TMPDIR fix and successful end-to-end test

The first full-sample test progressed through mapping and strand autodetection but later failed when GNU `sort` attempted to use `/local_scratch/<JOBID>`. This Slurm node-local path was not visible inside the Apptainer container.

The validated fix is:

```bash
export TMPDIR=/scratch/ssun41/tmp
mkdir -p "$TMPDIR"
```

with:

```bash
--bind "$TMPDIR:$TMPDIR"
```

in `apptainer exec`.

A clean project at `/scratch/ssun41/pipeline_test` was then tested using 100,000 paired reads from `10_M0_Female`. The complete `MM38 -> REPROD` workflow finished successfully. This validates the v4.2.3 container, project-local initialization, corrected R1/R2 parser, shared mouse references, strand autodetection, counting workflow, and explicit TMPDIR configuration together.

------------------------------------------------------------------------

# 21. Logs and troubleshooting

The pipeline redirects much of its sample-specific output under:

``` text
debug/
```

Useful files include:

``` text
debug/<sample>.out
debug/<sample>.err
debug/<sample>.log
```

Monitor:

``` bash
tail -f debug/<sample>.log
```

Stop `tail -f` with `Ctrl+C`; this does not stop the Slurm job.

Also inspect the Slurm output/error files:

``` bash
cat <job>.out
cat <job>.err
```

If a mapping step fails, check both Slurm and `debug/` logs before
modifying the pipeline.

------------------------------------------------------------------------

# 22. Validation checklist after container changes

Whenever the container is rebuilt:

``` text
[ ] Git working tree reviewed
[ ] Intended changes committed
[ ] GitHub Actions/container build successful
[ ] Fresh SIF pulled without stale cache
[ ] STAR version checked
[ ] run_mapping.sh found
[ ] rnsq-init.sh found
[ ] rnsq-mkrawsamplelist.sh found
[ ] R1/R2 parser tested
[ ] project initialization tested
[ ] raw_file_list checked
[ ] sample_list checked
[ ] one real sample mapped successfully
[ ] old SIF retained until validation completes
```

Only after these checks should the new SIF replace the production image.

------------------------------------------------------------------------

# 23. Validation checklist after reference changes

For a genomic database:

``` text
[ ] sequence.fa exists
[ ] genes.gtf exists
[ ] annot.tsv exists
[ ] annot_exon.tsv exists if required
[ ] exon-intron.saf exists if required
[ ] rm.saf exists for repeat genomic counting
[ ] STAR/ exists
[ ] STAR build finished successfully
[ ] contig naming is consistent between FASTA/GTF/SAF
```

For REP/REPROD:

``` text
[ ] Dfam source version recorded
[ ] sequence.fa exists
[ ] genes.gtf exists
[ ] annot.tsv exists
[ ] STAR/ exists
[ ] STAR consensus index completed successfully
```

------------------------------------------------------------------------

# 24. Methods/reference versions

The pipeline documentation records:

``` text
STAR:           2.7.10b
featureCounts:  Subread 2.0.3
fastp:          0.23.2 (optional QC/trimming)
```

Reference versions:

``` text
Human: hg38.p14 / GENCODE release 44 / Dfam 3.8
Mouse: GRCm38.p6 / GENCODE release M25 / Dfam 3.5
```

The pipeline maps reads to the genome with STAR, assigns reads to
GENCODE genes and Dfam repeat annotations with featureCounts, remaps
unassigned reads to Dfam consensus sequences, and combines repeat
information from genomic and consensus mapping.

------------------------------------------------------------------------

# 25. Maintenance principles

1.  **Never put project data or project-specific configuration into the
    central software directory.**
2.  Keep one central production SIF for lab users.
3.  Keep shared reference databases separate from individual projects.
4.  Every project receives its own `config.sh`.
5.  Test script changes outside the production container first.
6.  Commit changes to Git before rebuilding the container.
7.  Pull a new SIF under a temporary filename.
8.  Validate on a compute node before replacing production.
9.  Keep the previous production SIF until the new one has passed an
    end-to-end test.
10. Record future changes in the change log below.

------------------------------------------------------------------------

# 26. Change log

## 2026-10 --- BlueHive reconstruction

-   Reconstructed RNA-seq v4.2.3 execution environment on BlueHive.
-   Built OCI container and converted/pulled it as an Apptainer SIF.
-   Validated STAR 2.7.10b.
-   Rebuilt mouse MM38 genomic STAR reference.
-   Rebuilt mouse Dfam 3.5 repeat reference and REPROD STAR index.
-   Prepared the BlueHive human HG38 reference workflow.
-   Generated required genomic annotation helper outputs.
-   Updated R1/R2 FASTQ detection and sample-name parsing.
-   Changed the recommended workflow so each project owns its own
    `config.sh`.
-   Added `rnsq-init.sh` project initialization workflow.
-   Validated project initialization and sample-list generation.
-   Submitted an end-to-end real-sample MM38 + REPROD test through
    Slurm.
-   Created a student-facing BlueHive README and this administrator
    build log.

------------------------------------------------------------------------

# 27. Future changes

Add future maintenance notes here using:

``` text
YYYY-MM-DD
- What changed
- Why it changed
- Git commit
- Container tag
- Reference changes, if any
- Validation performed
```

This provides a simple reproducibility trail for future Sun Lab members
and pipeline maintainers.


------------------------------------------------------------------------

## 2026-10-09 validation update

- Diagnosed the BlueHive `/local_scratch/<JOBID>` container visibility issue.
- Standardized mapping jobs on `TMPDIR=/scratch/ssun41/tmp` with an explicit Apptainer bind.
- Successfully completed the end-to-end `MM38 -> REPROD` pipeline using 100,000 paired reads from `10_M0_Female`.


------------------------------------------------------------------------

## 2026-10-09 shared lab deployment

- Copied the validated v4.2.3 SIF into the Sun Lab shared scratch allocation.
- Production lab-facing SIF path: `/scratch/ssun41_lab/shared/software/rnaseq-stable/rnaseq-4.2.3.sif`.
- The SIF is owned by `ssun41:ssun41_lab` and is group-readable/executable, allowing lab members to use the container without access to `/scratch/ssun41`.
- A login-node execution test reached the SIF but returned the known BlueHive user-namespace restriction. Container execution must therefore continue on compute nodes or through Slurm.
