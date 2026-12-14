#!/bin/bash
#PBS -N maxquant
#PBS -l nodes=cu01:ppn=10,mem=10gb
#PBS -e /home/qsublog
#PBS -o /home/qsublog
#PBS -q cu
#PBS -t 1

#1. All anaconda2 and miniconda3 were setup at /opt/software
# You can source the two packages to import your software
#source /opt/software/miniconda3/bin/activate
#source /opt/software/anaconda2/bin/activate

#2.Job Start Times
echo "Job Start at `date`"

#3.Get PBS parameter, The most used are nprocs and jobid
nprocs=`wc -l < $PBS_NODEFILE`


#4.Setup temp disk at computer nodes

uid="ljx" #change to your user id, I using zhiyan
ls_date=`date +m%d%H%M%S` #Using date and time as random number
#uniqPath=${uid}_${ls_date}_${PBS_ARRAYID}  #Uniq String
#tmpdir=/tmpdisk
#echo "the temprory directory is $tmpdir"
#mkdir -p ${tmpdir}/${Work_dir}
#cd ${tmpdir}/${Work_dir}
#echo "Current working directory is ${tmpdir}/${Work_dir}>)"
#---------------------------------------------------------------
cd /tmpdisk/ljx
singularity exec -B /tmpdisk/ljx:/tmpdisk/ljx ~/bin/mono.sif mono ~/bin/MaxQuant_v_1.4.10.0/bin/MaxQuantCmd.exe ~/bin/mqpar_new.xml
echo "results files at ${Work_dir}"
#---------------------------------------------------------------
#echo "Remove tmp files at ${Work_dir}"
#rm -rf ${tmpdir}/${Work_dir}
echo "Job finished at:" `date`
