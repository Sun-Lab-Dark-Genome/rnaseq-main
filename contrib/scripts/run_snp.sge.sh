#$ -S /bin/sh
#$ -pe smp 5
#$ -l mem=1G
#$ -cwd
#$ -o sge.out -e sge.err
#$ -q standard.q

# number of threads
NT=5

[ -n "$1" ] && REF="$1" || REF="ENS"

BN=$(awk NR==$SGE_TASK_ID sample_list)

. ./config.sh

mkdir -p "SNP/${BN}_${REF}"
cd "SNP/${BN}_${REF}"

pigz -d -c -p $NT "$DATA_ROOT/SAM/${BN}_${REF}.sam.gz" > aln.sam
ln -s "$INDEX_ROOT/$REF/sequence.fa" .

R --no-save  << EOF
library(Rsubread)
exactSNP("aln.sam", isBAM=FALSE, "sequence.fa", outputFile="SNP.VCF",
	nthreads=$NT)
EOF

rm aln.sam sequence.fa

pigz -p $NT SNP.VCF

mkdir -p "$DATA_ROOT/SNP"
mv SNP.VCF.gz "$DATA_ROOT/SNP/${BN}_${REF}.VCF.gz"

