#!/bin/bash
# Modified from exceRpt v5.0.0 (original project by The exceRpt authors)
# Modified in 2025 for Sus scrofa (Sscrofa11.1.109) analysis.
# This file is licensed under the GNU General Public License v3.0.

#PBS -N exeRpt
#PBS -l nodes=1:ppn=5,mem=12gb
#PBS -e /home/DIP2_EVs/qsublog/yunaixiang
#PBS -o /home/DIP2_EVs/qsublog/yunaixiang
#PBS -q cu
#PBS -t 1-8

#1. All anaconda2 and miniconda3 were setup at /opt/software
source /opt/software/anaconda2/bin/activate
source /opt/software/miniconda3/bin/activate
#2.Job Start Times
echo "Job Start at `date`"

#3.Get PBS parameter, The most used are nprocs and jobid
nprocs=`wc -l < $PBS_NODEFILE`


#4.Setup temp disk at computer nodes

uid="ynx" #change to your user id, I using zhiyan
ls_date=`date +m%d%H%M%S` #Using date and time as random number
Work_dir=${uid}_${ls_date}_${PBS_ARRAYID}  #Uniq String
tmpdir=/tmpdisk
echo "the temprory directory is $tmpdir"
mkdir -p ${tmpdir}/${Work_dir}
cd ${tmpdir}/${Work_dir}
echo "Current working directory is ${tmpdir}/${Work_dir}"
echo "Using $nprocs processing"
##################################################################

##file information
RESULT_DIR=/home/DIP2_EVs/results/smallRNA_pig_EVs/
SAMPLE_ID=`head -n ${PBS_ARRAYID} /home/yunaixiang/EVS_files/smallRNA_pig_EVs/id.txt | tail -1`
#SAMPLE_ID=230821037-airtube
OUTPUT_DIR=${tmpdir}/${Work_dir}
INPUT_FILE=/home/yunaixiang/EVS_files/smallRNA_pig_EVs/${SAMPLE_ID}.fq.gz
RAW_DATA=/home/yunaixiang/EVS_files/smallRNA_pig_EVs/${SAMPLE_ID}.fq.gz
##exceRpt information
EXCERPT_VERSION=5.0.0
EXE_DIR=/home/DIP2_EVs/bin/exceRpt
PIPELINE_NAME=exceRpt_smallRNA

##data information
GTF=Sus_scrofa.Sscrofa11.1.109.gtf
DATABASE_PATH=${EXE_DIR}/DATABASE
MAIN_ORGANISM_GENOME_ID=Sus11.1
ENDOGENOUS_LIB_PRIORITY=miRNA,tRNA,piRNA,gencode,circRNA

## For sample quality control (QC)
MIN_TRANSCRIPTOME_MAPPED=100000
MIN_GENOME_TRANSCRIPTOME_RATIO=0.5

##dependent software infromation
JAVA_EXE=/usr/bin/java
EXCERPT_TOOLS_EXE=${EXE_DIR}/exceRpt_Tools.jar
BBDUK_EXE=/home/DIP2_EVs/bin/exceRpt/bin/bbmap/bbduk.sh
STAR_EXE=/home/DIP2_EVs/bin/STAR
SAMTOOLS_EXE=/opt/software/miniconda3/bin/samtools

##running parameter
N_THREADS=5
SAMTOOLS_SORT_MEM=2G
JAVA_RAM=10G
MIN_READ_LENGTH=16
LARGE_FILE_REMOVE=yes

##data and time
ts=`/bin/date "+%Y-%m-%d--%H:%M:%S"`

##
##reads clean file and start pipline
##

mkdir -p ${OUTPUT_DIR}/${SAMPLE_ID}
echo -e "${ts} ${PIPELINE_NAME}: Created results dir: ${OUTPUT_DIR}/${SAMPLE_ID}\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: BEGIN exceRpt smallRNA-seq pipeline v.${EXCERPT_VERSION} for sample ${SAMPLE_ID}\n======================\n" > ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: BEGIN \n" > ${OUTPUT_DIR}/${SAMPLE_ID}.err
#cp ${CLEAN_FILE} ${SAMPLE_ID}.clipped.trimmed.fastq.gz
#zcat ${SAMPLE_ID}.clipped.trimmed.fastq.gz | wc -l | awk '{print "input clean reads\t"$0/4""}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats
zcat ${RAW_DATA} | wc -l | awk '{print "input\t"$0/4""}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats
zcat ${INPUT_FILE} | wc -l | awk '{print "successfully_clipped\t"$0/4""}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats

##
## FILTER clipped reads that have poor overall base quality  &  Remove homopolymer repeats
##

#Filter clipped reads that have poor overall base quality 
echo -e "======================\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: Filtering reads by base quality:\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: ${BBDUK_EXE} in=${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.fastq.gz out=${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.tmp minlen=${MIN_READ_LENGTH} threads=${N_THREADS} qtrim=r trimq=10 maq=10 \n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err
${BBDUK_EXE} in=${INPUT_FILE} out=${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.tmp minlen=${MIN_READ_LENGTH} threads=${N_THREADS} qtrim=r trimq=10 maq=10 2>>${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.tmp.log
grep "Result: " ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.tmp.log | awk '{print "passed_quality_filter\t"$2}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats
echo -e "${ts} ${PIPELINE_NAME}: Finished filtering clipped reads that have poor overall base quality \n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log

# Filter homopolymer reads {those that have too many single nt repeats}
echo -e "======================\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: Filtering homopolymer repeat reads:\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: ${JAVA_EXE} -Xmx${JAVA_RAM} -jar ${EXCERPT_TOOLS_EXE} RemoveHomopolymerRepeats -m 0.66 -i ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.tmp -o ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.fastq\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
${JAVA_EXE} -Xmx${JAVA_RAM} -jar ${EXCERPT_TOOLS_EXE} RemoveHomopolymerRepeats --verbose -m 0.66 -i ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.tmp -o ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.tmp2 >> ${OUTPUT_DIR}/${SAMPLE_ID}.log 2>> ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.REMOVEDRepeatReads.fastq
gzip --force ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.REMOVEDRepeatReads.fastq
rm ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.tmp
echo -e "${ts} ${PIPELINE_NAME}: Finished filtering homopolymer repeat reads\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
grep "Done.  Sequences removed" ${OUTPUT_DIR}/${SAMPLE_ID}.log | awk -F "=" '{print "failed_homopolymer_filter\t"$2}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats

#remove PhiX contamination
echo -e "======================\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: Filtering reads to remove PhiX contamination:\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: ${BBDUK_EXE} in=${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.tmp2 out=${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.fastq.gz minlen=${MIN_READ_LENGTH} threads=${N_THREADS} qtrim=r trimq=10 maq=10 \n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err
${BBDUK_EXE} in=${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.tmp2 out=${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.fastq minlen=${MIN_READ_LENGTH} threads=${N_THREADS} ref=${DATABASE_PATH}/phiX.fa k=31 hdist=1 2>>${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.tmp.PhiX.log
gzip --force ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.fastq
grep "Result: " ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.tmp.PhiX.log | awk '{print "passed_phiX_filter\t"$2}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats
rm ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.tmp2

##
## Assess Read-lengths after clipping
##

echo -e "======================" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: Calculating length distribution of clipped reads:\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: ${JAVA_EXE} -Xmx${JAVA_RAM} -jar ${EXCERPT_TOOLS_EXE} GetSequenceLengths ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.fastq > ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.readLengths.txt 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
gunzip -c ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.fastq.gz > ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.fastq
${JAVA_EXE} -Xmx${JAVA_RAM} -jar ${EXCERPT_TOOLS_EXE} GetSequenceLengths ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.fastq > ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.readLengths.txt 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err
rm ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.fastq
echo -e "${ts} ${PIPELINE_NAME}: Finished calculating read-lengths\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log

##
## Perform FastQC after adapter removal
##

echo -e "======================" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: Running FastQC on clipped reads:\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: \n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
${JAVA_EXE} -classpath ${EXE_DIR}/bin/FastQC:${EXE_DIR}/bin/FastQC/sam-1.103.jar:${EXE_DIR}/bin/FastQC/jbzip2-0.9.jar -Xmx${JAVA_RAM} -Dfastqc.threads=${N_THREADS} -Dfastqc.unzip=false -Dfastqc.output_dir=${OUTPUT_DIR}/${SAMPLE_ID}/ uk/ac/babraham/FastQC/FastQCApplication ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.fastq.gz >> ${OUTPUT_DIR}/${SAMPLE_ID}.log 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err

##
## MAP to UniVec and rRNA sequences
##

echo -e "======================\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: Mapping reads to contaminant sequences in UniVec and ribosomal RNAs using STAR:\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: ${COMMAND_MAP_UNIVEC_AND_RRNA}\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
${STAR_EXE} --runThreadN ${N_THREADS} --outFileNamePrefix ${OUTPUT_DIR}/${SAMPLE_ID}/filteringAlignments_UniVec_and_rRNA_ --genomeDir ${DATABASE_PATH}/${MAIN_ORGANISM_GENOME_ID}/STAR_INDEX_Univec_rRNA --readFilesIn ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.fastq.gz --readFilesCommand "gunzip -c" --outReadsUnmapped Fastx --parametersFiles ${DATABASE_PATH}/STAR_Parameters_Endogenous_smallRNA.in --outFilterMatchNmin ${MIN_READ_LENGTH} >> ${OUTPUT_DIR}/${SAMPLE_ID}.log 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err; \
${SAMTOOLS_EXE} view ${OUTPUT_DIR}/${SAMPLE_ID}/filteringAlignments_UniVec_and_rRNA_Aligned.out.bam | awk '{print $3}' | sort -k 2,2 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err | uniq -c > ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.UniVec_and_rRNA.counts 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err; \
${SAMTOOLS_EXE} view ${OUTPUT_DIR}/${SAMPLE_ID}/filteringAlignments_UniVec_and_rRNA_Aligned.out.bam | awk '{print $1}' | sort 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err | uniq -c | wc -l > ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.UniVec_and_rRNA.readCount 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err; \
gzip -c ${OUTPUT_DIR}/${SAMPLE_ID}/filteringAlignments_UniVec_and_rRNA_Unmapped.out.mate1 > ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.noUniVecOrRiboRNA.fastq.gz; \
rm ${OUTPUT_DIR}/${SAMPLE_ID}/filteringAlignments_UniVec_and_rRNA_Unmapped.out.mate1
echo -e "${ts} ${PIPELINE_NAME}: Finished mapping reads to contaminant sequences in UniVec and ribosomal RNAs using STAR:\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log

##
## Perform FastQC again after rRNA / UniVec removal
##

echo -e "======================" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: Running FastQC on cleaned reads:\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: ${JAVA_EXE} -classpath ${EXE_DIR}/bin/FastQC:${EXE_DIR}/bin/FastQC/sam-1.103.jar:${EXE_DIR}/bin/FastQC/jbzip2-0.9.jar -Xmx${JAVA_RAM} -Dfastqc.threads=${N_THREADS} -Dfastqc.unzip=false -Dfastqc.output_dir=${OUTPUT_DIR}/${SAMPLE_ID}/ uk/ac/babraham/FastQC/FastQCApplication ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.noUniVecOrRiboRNA.fastq.gz >> ${OUTPUT_DIR}/${SAMPLE_ID}.log 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
${JAVA_EXE} -classpath ${EXE_DIR}/bin/FastQC:${EXE_DIR}/bin/FastQC/sam-1.103.jar:${EXE_DIR}/bin/FastQC/jbzip2-0.9.jar -Xmx${JAVA_RAM} -Dfastqc.threads=${N_THREADS} -Dfastqc.unzip=false -Dfastqc.output_dir=${OUTPUT_DIR}/${SAMPLE_ID}/ uk/ac/babraham/FastQC/FastQCApplication ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.noUniVecOrRiboRNA.fastq.gz >> ${OUTPUT_DIR}/${SAMPLE_ID}.log 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err
echo -e "${ts} ${PIPELINE_NAME}: Finished running FastQC\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log

##
## Map reads to the endogenous genome and transcriptome
##

## map ALL READS to the GENOME {STAR ungapped}
echo -e "======================\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: Mapping reads to the genome of the primary organism:\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: ${STAR_EXE} --runThreadN ${N_THREADS} --outFileNamePrefix ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genome_ --genomeDir ${DATABASE_PATH}/${MAIN_ORGANISM_GENOME_ID}/STAR_INDEX_genome --readFilesIn ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.noUniVecOrRiboRNA.fastq.gz --readFilesCommand "gunzip -c" --outReadsUnmapped Fastx --parametersFiles ${DATABASE_PATH}/STAR_Parameters_Endogenous_smallRNA.in --outFilterMatchNmin ${MIN_READ_LENGTH} >> ${OUTPUT_DIR}/${SAMPLE_ID}.log 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
${STAR_EXE} --runThreadN ${N_THREADS} --outFileNamePrefix ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genome_ --genomeDir ${DATABASE_PATH}/${MAIN_ORGANISM_GENOME_ID}/STAR_INDEX_genome --readFilesIn ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.noUniVecOrRiboRNA.fastq.gz --readFilesCommand "gunzip -c" --outReadsUnmapped Fastx --parametersFiles ${DATABASE_PATH}/STAR_Parameters_Endogenous_smallRNA.in --outFilterMatchNmin ${MIN_READ_LENGTH} >> ${OUTPUT_DIR}/${SAMPLE_ID}.log 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err
echo -e "${ts} ${PIPELINE_NAME}: Finished mapping to the genome of the primary organism\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
${SAMTOOLS_EXE} fastq ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genome_Aligned.out.bam > ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genome_Mapped.out.mate1

## map ALL READS to the TRANSCRIPTOME {STAR ungapped}
echo -e "======================\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log

#Mapping genome-aligned reads to the transcriptome of the primary organism
echo -e "${ts} ${PIPELINE_NAME}: Mapping genome-aligned reads to the transcriptome of the primary organism:\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: ${STAR_EXE} --runThreadN ${N_THREADS} --outFileNamePrefix ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeMapped_transcriptome_ --readFilesIn ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genome_Mapped.out.mate1 --outReadsUnmapped Fastx --genomeDir ${DATABASE_PATH}/${MAIN_ORGANISM_GENOME_ID}/STAR_INDEX_transcriptome --parametersFiles ${DATABASE_PATH}/STAR_Parameters_Endogenous_smallRNA.in --outFilterMatchNmin ${MIN_READ_LENGTH} --readFilesCommand - >> ${OUTPUT_DIR}/${SAMPLE_ID}.log 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log

${STAR_EXE} --runThreadN ${N_THREADS} --outFileNamePrefix ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeMapped_transcriptome_ --readFilesIn ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genome_Mapped.out.mate1 --outReadsUnmapped Fastx --genomeDir ${DATABASE_PATH}/${MAIN_ORGANISM_GENOME_ID}/STAR_INDEX_transcriptome --parametersFiles ${DATABASE_PATH}/STAR_Parameters_Endogenous_smallRNA.in --outFilterMatchNmin ${MIN_READ_LENGTH} --readFilesCommand - >> ${OUTPUT_DIR}/${SAMPLE_ID}.log 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err
echo -e "${ts} ${PIPELINE_NAME}: Finished mapping genome-aligned reads to the transcriptome of the primary organism\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
gzip -c ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeMapped_transcriptome_Unmapped.out.mate1 > ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeMapped_transcriptome_Unmapped.R1.fastq.gz

#Mapping genome-unaligned reads to the transcriptome of the primary organism
echo -e "${ts} ${PIPELINE_NAME}: Mapping genome-unaligned reads to the transcriptome of the primary organism:\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: ${STAR_EXE} --runThreadN ${N_THREADS} --outFileNamePrefix ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeUnmapped_transcriptome_ --readFilesIn ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genome_Unmapped.out.mate1 --outReadsUnmapped Fastx --genomeDir ${DATABASE_PATH}/${MAIN_ORGANISM_GENOME_ID}/STAR_INDEX_transcriptome --parametersFiles ${DATABASE_PATH}/STAR_Parameters_Endogenous_smallRNA.in --outFilterMatchNmin ${MIN_READ_LENGTH} --readFilesCommand - >> ${OUTPUT_DIR}/${SAMPLE_ID}.log 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log

${STAR_EXE} --runThreadN ${N_THREADS} --outFileNamePrefix ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeUnmapped_transcriptome_ --readFilesIn ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genome_Unmapped.out.mate1 --outReadsUnmapped Fastx --genomeDir ${DATABASE_PATH}/${MAIN_ORGANISM_GENOME_ID}/STAR_INDEX_transcriptome --parametersFiles ${DATABASE_PATH}/STAR_Parameters_Endogenous_smallRNA.in --outFilterMatchNmin ${MIN_READ_LENGTH} --readFilesCommand - >> ${OUTPUT_DIR}/${SAMPLE_ID}.log 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err
echo -e "${ts} ${PIPELINE_NAME}: Finished mapping genome-unaligned reads to the transcriptome of the primary organism\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
gzip -c ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeUnmapped_transcriptome_Unmapped.out.mate1 > ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeUnmapped_transcriptome_Unmapped.R1.fastq.gz

## Count # mapped reads
cat ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genome_Log.final.out | grep "Number of input reads" | awk -F "\t" '{print "reads_used_for_alignment\t"$2}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats
cat ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genome*apped_transcriptome_Log.final.out | grep "Number of input reads\|Uniquely mapped reads number\|Number of reads mapped to multiple loci" | sed '2,4d' | awk -F "\t" '{SUM+=$2}END{print "genome\t"SUM}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats

## Compress STAR logs
gzip --force ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeMapped_transcriptome_Log.out
gzip --force ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeUnmapped_transcriptome_Log.out

## Tidy up
rm ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genome_SJ.out.tab
rm ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeUnmapped_transcriptome_SJ.out.tab
rm ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genome_Mapped.out.mate1
rm ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genome_Unmapped.out.mate1
rm ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeMapped_transcriptome_Unmapped.out.mate1
rm ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeUnmapped_transcriptome_Unmapped.out.mate1

##
## Do QC on alignments
##

## CIGAR QC on endogenous genome alignments
echo -e "======================\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: Performing CIGAR QC on endogenous genome alignments:\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: ${JAVA_EXE} -Xmx${JAVA_RAM} -jar ${EXCERPT_TOOLS_EXE} CIGAR_2_PWM -f ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genome_Aligned.out.bam > ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genome_Aligned.out.bam.CIGARstats.txt 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.log" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
${JAVA_EXE} -Xmx${JAVA_RAM} -jar ${EXCERPT_TOOLS_EXE} CIGAR_2_PWM -f ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genome_Aligned.out.bam > ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genome_Aligned.out.bam.CIGARstats.txt 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: Finished performing CIGAR QC on endogenous genome alignments\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log

## Sort endogenous transcriptome alignments
echo -e "${ts} ${PIPELINE_NAME}: Sorting endogenous transcriptome alignments:\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: ${SAMTOOLS_EXE} sort -n -@ ${N_THREADS} -m ${SAMTOOLS_SORT_MEM} -O bam -T ${OUTPUT_DIR}/${SAMPLE_ID}/tmp ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeMapped_transcriptome_Aligned.out.bam > ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeMapped_transcriptome_Aligned.out.sorted.bam 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.log" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
${SAMTOOLS_EXE} sort -n -@ ${N_THREADS} -m ${SAMTOOLS_SORT_MEM} -O bam -T ${OUTPUT_DIR}/${SAMPLE_ID}/tmp ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeMapped_transcriptome_Aligned.out.bam > ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeMapped_transcriptome_Aligned.out.sorted.bam 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: Finished sorting endogenous transcriptome alignments\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log

##Perform read-coverage QC on endogenous transcriptome alignments
echo -e "${ts} ${PIPELINE_NAME}: Performing read-coverage QC on endogenous transcriptome alignments:\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: gunzip -c ${DATABASE_PATH}/${MAIN_ORGANISM_GENOME_ID}/${GTF}.gz > ${OUTPUT_DIR}/${GTF}" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
gunzip -c ${DATABASE_PATH}/${MAIN_ORGANISM_GENOME_ID}/${GTF}.gz > ${OUTPUT_DIR}/${GTF} 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: ${JAVA_EXE} -Xmx${JAVA_RAM} -jar ${EXCERPT_TOOLS_EXE} ReadCoverage -exceRpt -a ${OUTPUT_DIR}/${GTF} -f ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeMapped_transcriptome_Aligned.out.sorted.bam 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.log" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
${JAVA_EXE} -Xmx${JAVA_RAM} -jar ${EXCERPT_TOOLS_EXE} ReadCoverage -exceRpt -a ${OUTPUT_DIR}/${GTF} -f ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeMapped_transcriptome_Aligned.out.sorted.bam 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.log
rm ${OUTPUT_DIR}/${GTF}
echo -e "${ts} ${PIPELINE_NAME}: Finished performing read-coverage QC on endogenous transcriptome alignments\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
rm ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeMapped_transcriptome_Aligned.out.sorted.bam

## process alignments
echo -e "======================\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
#Assign reads
echo -e "${ts} ${PIPELINE_NAME}: Assigning and sorting reads:\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: ${JAVA_EXE} -Xmx${JAVA_RAM} -jar ${EXCERPT_TOOLS_EXE} ProcessEndogenousAlignments --libPriority ${ENDOGENOUS_LIB_PRIORITY} --genomeMappedReads ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeMapped_transcriptome_Aligned.out.bam --transcriptomeMappedReads ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeUnmapped_transcriptome_Aligned.out.bam --hairpin2genome ${DATABASE_PATH}/${MAIN_ORGANISM_GENOME_ID}/miRNA_precursor2genome.sam --mature2hairpin ${DATABASE_PATH}/${MAIN_ORGANISM_GENOME_ID}/miRNA_mature2precursor.sam --dict ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_Accepted.dict 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.log | sort -k 2,2 -k 1,1 > ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_Accepted.txt\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
${JAVA_EXE} -Xmx${JAVA_RAM} -jar ${EXCERPT_TOOLS_EXE} ProcessEndogenousAlignments --libPriority ${ENDOGENOUS_LIB_PRIORITY} --genomeMappedReads ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeMapped_transcriptome_Aligned.out.bam --transcriptomeMappedReads ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeUnmapped_transcriptome_Aligned.out.bam --hairpin2genome ${DATABASE_PATH}/${MAIN_ORGANISM_GENOME_ID}/miRNA_precursor2genome.sam --mature2hairpin ${DATABASE_PATH}/${MAIN_ORGANISM_GENOME_ID}/miRNA_mature2precursor.sam --dict ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_Accepted.dict 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.log | sort -k 2,2 -k 1,1 > ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_Accepted.txt
echo -e "${ts} ${PIPELINE_NAME}: Finished assigning and sorting reads\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log

#Quantify all annotated RNAs
echo -e "${ts} ${PIPELINE_NAME}: Quantifying:\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: ${JAVA_EXE} -Xmx${JAVA_RAM} -jar ${EXCERPT_TOOLS_EXE} QuantifyEndogenousAlignments --dict ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_Accepted.dict --acceptedAlignments ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_Accepted.txt --outputPath ${OUTPUT_DIR}/${SAMPLE_ID}\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
${JAVA_EXE} -Xmx${JAVA_RAM} -jar ${EXCERPT_TOOLS_EXE} QuantifyEndogenousAlignments --dict ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_Accepted.dict --acceptedAlignments ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_Accepted.txt --outputPath ${OUTPUT_DIR}/${SAMPLE_ID} 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.log

# Summarise alignment statistics
cat ${OUTPUT_DIR}/${SAMPLE_ID}/readCounts_miRNAmature_sense.txt | awk '{SUM+=$4}END{printf "miRNA_sense\t%.0f\n",SUM}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats
#cat ${OUTPUT_DIR}/${SAMPLE_ID}/readCounts_miRNAmature_antisense.txt | awk '{SUM+=$4}END{printf "miRNA_antisense\t%.0f\n",SUM}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats
cat ${OUTPUT_DIR}/${SAMPLE_ID}/readCounts_miRNAprecursor_sense.txt | awk '{SUM+=$4}END{printf "miRNAprecursor_sense\t%.0f\n",SUM}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats
cat ${OUTPUT_DIR}/${SAMPLE_ID}/readCounts_miRNAprecursor_antisense.txt | awk '{SUM+=$4}END{printf "miRNAprecursor_antisense\t%.0f\n",SUM}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats
cat ${OUTPUT_DIR}/${SAMPLE_ID}/readCounts_tRNA_sense.txt | awk '{SUM+=$4}END{printf "tRNA_sense\t%.0f\n",SUM}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats
cat ${OUTPUT_DIR}/${SAMPLE_ID}/readCounts_tRNA_antisense.txt | awk '{SUM+=$4}END{printf "tRNA_antisense\t%.0f\n",SUM}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats
cat ${OUTPUT_DIR}/${SAMPLE_ID}/readCounts_piRNA_sense.txt | awk '{SUM+=$4}END{printf "piRNA_sense\t%.0f\n",SUM}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats
cat ${OUTPUT_DIR}/${SAMPLE_ID}/readCounts_piRNA_antisense.txt | awk '{SUM+=$4}END{printf "piRNA_antisense\t%.0f\n",SUM}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats
cat ${OUTPUT_DIR}/${SAMPLE_ID}/readCounts_gencode_sense.txt | awk '{SUM+=$4}END{printf "gencode_sense\t%.0f\n",SUM}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats
cat ${OUTPUT_DIR}/${SAMPLE_ID}/readCounts_gencode_antisense.txt | awk '{SUM+=$4}END{printf "gencode_antisense\t%.0f\n",SUM}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats
cat ${OUTPUT_DIR}/${SAMPLE_ID}/readCounts_circRNA_sense.txt | awk '{SUM+=$4}END{printf "circularRNA_sense\t%.0f\n",SUM}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats
cat ${OUTPUT_DIR}/${SAMPLE_ID}/readCounts_circRNA_antisense.txt | awk '{SUM+=$4}END{printf "circularRNA_antisense\t%.0f\n",SUM}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats

# Count reads not mapping to the genome or to the libraries
gunzip -c ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeUnmapped_transcriptome_Unmapped.R1.fastq.gz | wc -l | awk '{print "not_mapped_to_genome_or_libs\t"($1/4)}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats

# Tidy up
gzip -c ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_Accepted.txt > ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_Accepted.txt.gz
rm ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_Accepted.txt

##
## Align reads to repetitive element sequences, just in case repetitive reads have not been mapped to the genome
##

##Align reads to repetitive element sequences
echo -e "======================\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: Mapping reads to repetitive elements in the host genome:\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: ${STAR_EXE} --runThreadN ${N_THREADS} --outFileNamePrefix ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_repetitiveElements_ --genomeDir ${DATABASE_PATH}/${MAIN_ORGANISM_GENOME_ID}/STAR_INDEX_repetitiveElements --readFilesIn ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeUnmapped_transcriptome_Unmapped.R1.fastq.gz --readFilesCommand "gunzip -c" --outReadsUnmapped Fastx --parametersFiles ${DATABASE_PATH}/STAR_Parameters_Endogenous_smallRNA.in --outFilterMatchNmin ${MIN_READ_LENGTH} >> ${OUTPUT_DIR}/${SAMPLE_ID}.log 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
${STAR_EXE} --runThreadN ${N_THREADS} --outFileNamePrefix ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_repetitiveElements_ --genomeDir ${DATABASE_PATH}/${MAIN_ORGANISM_GENOME_ID}/STAR_INDEX_repetitiveElements --readFilesIn ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeUnmapped_transcriptome_Unmapped.R1.fastq.gz --readFilesCommand "gunzip -c" --outReadsUnmapped Fastx --parametersFiles ${DATABASE_PATH}/STAR_Parameters_Endogenous_smallRNA.in --outFilterMatchNmin ${MIN_READ_LENGTH} >> ${OUTPUT_DIR}/${SAMPLE_ID}.log 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err
echo -e "${ts} ${PIPELINE_NAME}: Finished mapping to repetitive elements in the host genome\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log

##Assigned non-redundantly to annotated REs
${SAMTOOLS_EXE} view ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_repetitiveElements_Aligned.out.bam | grep -v "^@" | awk '{print $1}' | sort | uniq | wc -l | awk '{print "repetitiveElements\t"$0}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats
gzip -c ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_repetitiveElements_Unmapped.out.mate1 > ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_repetitiveElements_Unmapped.R1.fastq.gz
rm ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_repetitiveElements_Unmapped.out.mate1 

##
## map REMAINING reads to the genome allowing gaps / novel splices
##

echo -e "======================\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: Aligning remaining reads to the genome allowing gaps \n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: ${STAR_EXE} --runThreadN ${N_THREADS} --outFileNamePrefix ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeGapped_ --alignIntronMax 0 --alignIntronMin 21 --genomeDir ${DATABASE_PATH}/${MAIN_ORGANISM_GENOME_ID}/STAR_INDEX_genome --readFilesIn ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_repetitiveElements_Unmapped.R1.fastq.gz --readFilesCommand "gunzip -c" --outReadsUnmapped Fastx --parametersFiles ${DATABASE_PATH}/STAR_Parameters_Endogenous_smallRNA.in --outFilterMatchNmin ${MIN_READ_LENGTH} >> ${OUTPUT_DIR}/${SAMPLE_ID}.log 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
${STAR_EXE} --runThreadN ${N_THREADS} --outFileNamePrefix ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeGapped_ --alignIntronMax 0 --alignIntronMin 21 --genomeDir ${DATABASE_PATH}/${MAIN_ORGANISM_GENOME_ID}/STAR_INDEX_genome --readFilesIn ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_repetitiveElements_Unmapped.R1.fastq.gz --readFilesCommand "gunzip -c" --outReadsUnmapped Fastx --parametersFiles ${DATABASE_PATH}/STAR_Parameters_Endogenous_smallRNA.in --outFilterMatchNmin ${MIN_READ_LENGTH} >> ${OUTPUT_DIR}/${SAMPLE_ID}.log 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err
echo -e "${ts} ${PIPELINE_NAME}: Finished aligning remaining reads to the genome allowing gaps\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
${SAMTOOLS_EXE} view ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeGapped_Aligned.out.bam | grep -v "^@" | awk '{print $1}' | sort | uniq | wc -l | awk '{print "endogenous_gapped\t"$0}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats
gzip -c ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeGapped_Unmapped.out.mate1 > ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeGapped_Unmapped.R1.fastq.gz
rm ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeGapped_Unmapped.out.mate1

##
## Use the unmapped reads and search against all miRNAs in miRBase
##

## map reads to all miRNAs in miRBase
mkdir -p ${OUTPUT_DIR}/${SAMPLE_ID}/EXOGENOUS_miRNA
echo -e "======================\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: Mapping reads to all miRNAs in miRBase:\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo -e "${ts} ${PIPELINE_NAME}: ${STAR_EXE} --runThreadN ${N_THREADS} --outFileNamePrefix ${OUTPUT_DIR}/${SAMPLE_ID}/EXOGENOUS_miRNA/exogenous_miRBase_ --genomeDir ${DATABASE_PATH}/miRBase/STAR_INDEX_miRBaseAll --readFilesIn ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeGapped_Unmapped.R1.fastq.gz --readFilesCommand "gunzip -c" --outReadsUnmapped Fastx --parametersFiles ${DATABASE_PATH}/STAR_Parameters_Exogenous.in --outFilterMatchNmin ${MIN_READ_LENGTH} >> ${OUTPUT_DIR}/${SAMPLE_ID}.log 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
${STAR_EXE} --runThreadN ${N_THREADS} --outFileNamePrefix ${OUTPUT_DIR}/${SAMPLE_ID}/EXOGENOUS_miRNA/exogenous_miRBase_ --genomeDir ${DATABASE_PATH}/miRBase/STAR_INDEX_miRBaseAll --readFilesIn ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeGapped_Unmapped.R1.fastq.gz --readFilesCommand "gunzip -c" --outReadsUnmapped Fastx --parametersFiles ${DATABASE_PATH}/STAR_Parameters_Exogenous.in  --outFilterMatchNmin ${MIN_READ_LENGTH} >> ${OUTPUT_DIR}/${SAMPLE_ID}.log 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.err
echo -e "${ts} ${PIPELINE_NAME}: Finished mapping to all miRNAs in miRBase\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
gzip -c ${OUTPUT_DIR}/${SAMPLE_ID}/EXOGENOUS_miRNA/exogenous_miRBase_Unmapped.out.mate1 > ${OUTPUT_DIR}/${SAMPLE_ID}/EXOGENOUS_miRNA/exogenous_miRBase_Unmapped.R1.fastq.gz
rm ${OUTPUT_DIR}/${SAMPLE_ID}/EXOGENOUS_miRNA/exogenous_miRBase_Unmapped.out.mate1
echo -e "${ts} ${PIPELINE_NAME}: Assigning reads:\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log

## quantify read alignments using a slight hack of the endogenous alignment engine
#${JAVA_EXE} -Xmx${JAVA_RAM} -jar ${EXCERPT_TOOLS_EXE} ProcessEndogenousAlignments --forceLib miRNA --transcriptomeMappedReads ${OUTPUT_DIR}/${SAMPLE_ID}/EXOGENOUS_miRNA/exogenous_miRBase_Aligned.out.bam --hairpin2genome ${DATABASE_PATH}/miRBase/miRNA_precursor2genome.sam --mature2hairpin ${DATABASE_PATH}/miRBase/miRNA_mature2precursor.sam --dict ${OUTPUT_DIR}/${SAMPLE_ID}/EXOGENOUS_miRNA/exogenousAlignments_Accepted.dict 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.log | sort -k 2,2 -k 1,1 > ${OUTPUT_DIR}/${SAMPLE_ID}/EXOGENOUS_miRNA/exogenousAlignments_Accepted.txt
#${JAVA_EXE} -Xmx${JAVA_RAM} -jar ${EXCERPT_TOOLS_EXE} QuantifyEndogenousAlignments --dict ${OUTPUT_DIR}/${SAMPLE_ID}/EXOGENOUS_miRNA/exogenousAlignments_Accepted.dict --acceptedAlignments ${OUTPUT_DIR}/${SAMPLE_ID}/EXOGENOUS_miRNA/exogenousAlignments_Accepted.txt --outputPath ${OUTPUT_DIR}/${SAMPLE_ID}/EXOGENOUS_miRNA 2>> ${OUTPUT_DIR}/${SAMPLE_ID}.log
#gzip -c ${OUTPUT_DIR}/${SAMPLE_ID}/EXOGENOUS_miRNA/exogenousAlignments_Accepted.txt > ${OUTPUT_DIR}/${SAMPLE_ID}/EXOGENOUS_miRNA/exogenousMiRNAAlignments_Accepted.txt.gz
#rm ${OUTPUT_DIR}/${SAMPLE_ID}/EXOGENOUS_miRNA/exogenousAlignments_Accepted.txt
#cat ${OUTPUT_DIR}/${SAMPLE_ID}/EXOGENOUS_miRNA/exogenous_miRBase_Log.final.out | grep "Number of input reads" | awk -F "\t" '{print "input_to_exogenous_miRNA\t"$2}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats
#cat ${OUTPUT_DIR}/${SAMPLE_ID}/EXOGENOUS_miRNA/exogenous_miRBase_Log.final.out | grep "Uniquely mapped reads number\|Number of reads mapped to multiple loci" | awk -F "\t" '{SUM+=$2}END{print "exogenous_miRNA\t"SUM}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats

##
## Calculate QC result and compress core results files automatically
##

echo "${ts} ${PIPELINE_NAME}: END smallRNA-seq Pipeline for sample ${SAMPLE_ID}\n======================\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.log
echo "${ts} ${PIPELINE_NAME}: END\n" >> ${OUTPUT_DIR}/${SAMPLE_ID}.err
echo "#END OF STATS from the exceRpt smallRNA-seq pipeline. Run completed at ${ts}" >> ${OUTPUT_DIR}/${SAMPLE_ID}.stats
## Calculate QC result
cat ${OUTPUT_DIR}/${SAMPLE_ID}.stats | grep "^input" | head -n 1 | awk '{print $2}' > ${OUTPUT_DIR}/${SAMPLE_ID}.qctmp
cat ${OUTPUT_DIR}/${SAMPLE_ID}.stats | grep "^genome" | awk '{print $2}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.qctmp
cat ${OUTPUT_DIR}/${SAMPLE_ID}.stats | grep "sense" | awk '{SUM+=$2}END{print SUM}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.qctmp
cat ${OUTPUT_DIR}/${SAMPLE_ID}.qctmp | tr '\n' '\t' | awk '{result="FAIL"; ratio=0; if($2>0){ratio=$3/$2}; if(ratio>$(MIN_GENOME_TRANSCRIPTOME_RATIO) && $3>$(MIN_TRANSCRIPTOME_MAPPED))result="PASS"}END{print "QC_result: "result"\nInputReads: "$1"\nGenomeReads: "$2"\nTranscriptomeReads: "$3"\nTranscriptomeGenomeRatio: "ratio}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.qcResult
gunzip -c ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_Accepted.txt.gz | wc -l > ${OUTPUT_DIR}/${SAMPLE_ID}.qctmp
gunzip -c ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_Accepted.txt.gz | awk '{print $2}' | uniq | wc -l >> ${OUTPUT_DIR}/${SAMPLE_ID}.qctmp
cat ${OUTPUT_DIR}/${SAMPLE_ID}.qctmp | tr '\n' '\t' | awk '{if($1>0){print "TranscriptomeComplexity: "($2/$1)}else{print "TranscriptomeComplexity: 0"}}' >> ${OUTPUT_DIR}/${SAMPLE_ID}.qcResult
rm ${OUTPUT_DIR}/${SAMPLE_ID}.qctmp

## Compress core results files automatically
ls -lh ${OUTPUT_DIR}/${SAMPLE_ID} | awk '{print $9}' | grep "readCounts_\|.readLengths.txt\|_fastqc.zip\|.counts\|.knownAdapterSeq\|.adapterSeq\|.qualityEncoding\|.CIGARstats.txt\|.coverage.txt" | awk -v ID=$SAMPLE_ID '{print ID"/"$1}' > ${OUTPUT_DIR}/${SAMPLE_ID}_filesToCompress.txt; \
echo ${SAMPLE_ID}.log >> ${OUTPUT_DIR}/${SAMPLE_ID}_filesToCompress.txt; \
echo ${SAMPLE_ID}.stats >> ${OUTPUT_DIR}/${SAMPLE_ID}_filesToCompress.txt; \
echo ${SAMPLE_ID}.qcResult >> ${OUTPUT_DIR}/${SAMPLE_ID}_filesToCompress.txt; \
ls -lh ${OUTPUT_DIR}/${SAMPLE_ID} | awk '{print $9}' | grep "calibratormapped.counts" | awk -v ID=$SAMPLE_ID '{print ID"/"$1}' >> ${OUTPUT_DIR}/${SAMPLE_ID}_filesToCompress.txt; \
#ls -lh ${OUTPUT_DIR}/${SAMPLE_ID}/EXOGENOUS_miRNA | awk '{print $9}' | grep "readCounts_" | awk -v ID=$SAMPLE_ID '{print ID"/EXOGENOUS_miRNA/"$1}' >> ${OUTPUT_DIR}/${SAMPLE_ID}_filesToCompress.txt
tar -cvz -C ${OUTPUT_DIR} -T ${OUTPUT_DIR}/${SAMPLE_ID}_filesToCompress.txt -f ${OUTPUT_DIR}/${SAMPLE_ID}_CORE_RESULTS_v${EXCERPT_VERSION}.tgz 2> /dev/null
rm ${OUTPUT_DIR}/${SAMPLE_ID}_filesToCompress.txt


##
## Remove large files if needed
##
if [ $LARGE_FILE_REMOVE = "yes" ] 
then
	rm ${OUTPUT_DIR}/${SAMPLE_ID}/${SAMPLE_ID}.clipped.trimmed.filtered.noUniVecOrRiboRNA.fastq.gz
	rm ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeMapped_transcriptome_Unmapped.R1.fastq.gz
	rm ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeUnmapped_transcriptome_Unmapped.R1.fastq.gz
	rm ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_repetitiveElements_Unmapped.R1.fastq.gz
	rm ${OUTPUT_DIR}/${SAMPLE_ID}/endogenousAlignments_genomeGapped_Unmapped.R1.fastq.gz
else
	echo -e "large file remove fial, your code is $LARGE_FILE_REMOVE"
fi

##################################################################
cp -r ${tmpdir}/${Work_dir} ${RESULT_DIR}

echo "Remove tmp files at ${Work_dir}"
rm -rf ${tmpdir}/${Work_dir}
#conda deactivate
echo "Job finished at:" `date`
