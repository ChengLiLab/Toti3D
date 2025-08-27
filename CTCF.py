import numpy as np
import os
import pandas as pd
file_path = "1-Cleandata/"
dirs = os.listdir(file_path)
for s in dirs:
    os.system("mkdir -p 2-Fastqc/"+s)
    os.system("mkdir -p 4-bowtie/"+s)
    os.system("mkdir -p 6-rmdup/"+s)
    os.system("mkdir -p 7-rm_chrM_Pt/"+s)
    os.system("mkdir -p 9-bam_to_bed/"+s)
    os.system("mkdir -p 10-call_peak/"+s)

for s in dirs:
    os.system("fastqc -o 2-Fastqc/"+s+" -t 100 1-Cleandata/"+s+"/"+s+"_R1.fq.gz 1-Cleandata/"+s+"/"+s+"_R2.fq.gz -t 90")
for s in dirs:
    os.system("bowtie2 -p 140 -x 3-bowtie2_build/GRCm38_p6.cns -1 1-Cleandata//"+s+"/"+s+"_R1.fq.gz -2 1-Cleandata//"+s+"/"+s+"_R2.fq.gz --very-sensitive-local --no-unal --no-mixed --no-discordant --phred33 -I 10 -X 1000 | samtools sort -O bam -@ 10 -o - > 4-bowtie/"+s+"/"+s+".bam")
for s in dirs:
    os.system("samtools index 4-bowtie/"+s+"/"+s+".bam")
for s in dirs:
    os.system("samtools rmdup 4-bowtie/"+s+"/"+s+".bam 6-rmdup/"+s+"/"+s+"_rmdup.bam")
for s in dirs:
    os.system("samtools view -h 6-rmdup/"+s+"/"+s+"_rmdup.bam |grep -v chrM |grep -v Pt|samtools view -bS -o 7-rm_chrM_Pt/"+s+"/"+s+".bam")
    os.system("samtools index 7-rm_chrM_Pt/"+s+"/"+s+".bam")
bin_size = ["10","100"]
#conda activate hicexplorer
for bs in bin_size:
    for s in dirs:
        os.system("mkdir -p 8-bam_to_bigwig/"+bs+"/"+s)
        os.system("bamCoverage -bs "+bs+" -b 7-rm_chrM_Pt/"+s+"/"+s+".bam -o 8-bam_to_bigwig/"+bs+"/"+s+"/"+s+".bw --normalizeUsing RPKM -p 200")
for s in dirs:
    os.system("bamToBed -i 7-rm_chrM_Pt/"+s+"/"+s+".bam > 9-bam_to_bed/"+s+"/"+s+".bed")
for s in dirs:
    os.system("macs2 callpeak -t 9-bam_to_bed_merge/"+s+"/"+s+".bed -n 10-call_peak/"+s+"/"+s+" -q 0.01  --nomodel -B --SPMR")
dirs1 = ["1","2","3","4","5","6","7","8","9","10"]
for z in dirs1:
    os.system("mkdir -p CTCF_bedtools_CGme/peak-score/"+z+"level/")
    os.system("mkdir -p CTCF_bedtools_CGme/foldchange/"+z+"level/")
dirs2 = ["TPSvsTPSD","TPSvsTPSA"]
for s in dirs:
    for z in dirs1:
         os.system("bedtools intersect -a CGme_grade/CGme_grade_" + z + ".bed  -b diffbind_results-peak-score/" + s + "1_RPKM.txt -loj > CTCF_bedtools_CGme/peak-score/"+z+"level/" + s)
    for t in dirs2:
         os.system("bedtools intersect -a CGme_grade/CGme_grade_" + z + ".bed  -b diffbind_results-foldchange/" + t + "1_RPKM.txt -loj > CTCF_bedtools_CGme/foldchange/"+z+"level/" + t)
os.system("mkdir -p combine_boxplot_peak-score_CGme/peak-score")
os.system("mkdir -p combine_boxplot_foldchange_CGme/foldchange")
process1 = []
process2 = []
process1.append(["group","sample","value"])
process2.append(["group","sample","value"])
for s in dirs:
    for z in dirs1:
        with open("CTCF_bedtools_CGme/peak-score/"+z+"level/" + s) as f:
            lines = f.readlines()
            for i in range(len(lines)):
                line = lines[i].strip()
                sep_line = line.split('\t')
                if sep_line[6] != "."  :
                    process1.append([z,s,sep_line[6]])

savetxt("combine_boxplot_peak-score_CGme/peak-score/process_fold.csv",process1)         

for t in dirs2:
    for z in dirs1:
        with open("CTCF_bedtools_CGme/foldchange/"+z+"level/" + t) as f:
            lines = f.readlines()
            for i in range(len(lines)):
                line = lines[i].strip()
                sep_line = line.split('\t')
                if sep_line[6] != "."  :
                    process2.append([z,t,sep_line[6]])

savetxt("combine_boxplot_foldchange_CGme/foldchange/"+t+"/process_fold.csv",process2)         























