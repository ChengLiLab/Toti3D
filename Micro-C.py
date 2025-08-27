import numpy as np
import os
import pandas as pd
import cooler
import h5py
file_path = "1-Cleandata/"
dirs = os.listdir(file_path)
for s in dirs:
    os.system("mkdir -p 2-Fastqc/"+s)
    os.system("mkdir -p 3-Trim_galore-1/"+s)
    os.system("mkdir -p 5-fa_bam/"+s)
    os.system("mkdir -p 6-sam_pairsam/"+s)
    os.system("mkdir -p 7-sort_pairsam/"+s)
    os.system("mkdir -p 8-pairs_vs_sam/"+s)
    os.system("mkdir -p 8-pairs_vs_sam/"+s)

for s in dirs:
    os.system("fastqc -o 2-Fastqc/"+s+" -t 100 1-Cleandata/"+s+"/"+s+"_R1.fq.gz 1-Cleandata/"+s+"/"+s+"_R2.fq.gz -t 90")
for s in dirs:
    os.system("trim_galore -q 20 -j 120 --phred33 --fastqc --stringency 3 --length 20 -e 0.1 --paired 1-CleanData/"+s+"/"+s+"_R1.fq.gz 1-CleanData/"+s+"/"+s+"_R2.fq.gz --gzip -o 3-Trim_galore-1/"+s)
for s in dirs:
    os.system("python HiC-Pro_3.1.0/bin/utils/digest_genome.py -r ^GATC -o 5-MobI_mouse_bed/MobI_mouse.bed GRCm38_p6.fa")
for s in dirs:
    os.system("bwa mem -SP -T0 -t80 GRCm38_p6.fa 3-Trim_galore-1/"+s+"/"+s+"_R1_val_1.fq.gz 3-Trim_galore-1/"+s+"/"+s+"_R2_val_2.fq.gz > 5-fa_bam/"+s+"/"+s+"_aligned.sam")
for s in dirs:
    os.system("pairtools parse  --nproc-in 60 --nproc-out 60 --chroms-path GRCm38_p6.genome 5-fa_bam/"+s+"/"+s+"_aligned.sam -o  6-sam_pairsam/"+s+"/parsed.pairsam")
    os.system("pairtools sort --nproc 64  --tmpdir=/mnt/d/temp 6-sam_pairsam/"+ s +"/parsed.pairsam > 6-sam_pairsam/"+ s +"/sorted.pairsam")
for s in dirs:
    os.system("pairtools dedup --nproc-in 64 --nproc-out 64 --mark-dups --output-stats 7-sort_pairsam/"+s+"/stats.txt --output 7-sort_pairsam/"+s+"/dedup.pairsam 6-sam_pairsam/"+s+"/sorted.pairsam")
for s in dirs:
    os.system("pairtools split --nproc-in 64 --nproc-out 64 --output-pairs 8-pairs_vs_sam/"+s+"/mapped.pairs --output-sam 8-pairs_vs_sam/"+p+"/unsorted.bam 7-sort_pairsam/"+s+"/dedup.pairsam")
dirs2 = ["EPS","TPS","TPSA","TPSD"]
for t in dirs2:
    os.system("mkdir -p 9-merge-pairs/"+t)
    os.system("pairtools merge 8-pairs_vs_sam/"+t+"_1/mapped.pairs 8-pairs_vs_sam/"+t+"_2/mapped.pairs  8-pairs_vs_sam/"+t+"_3/mapped.pairs -o 9-merge-pairs/"+t+"/mapped.pairs") sort -k2,2d -k6,6d 11-merge-pairs/TPSD/mapped.pairs -o 11-merge-pairs/TPSD/sort.pairs -m
    os.system("sort -k2,2d -k6,6d 9-merge-pairs/"+t+"/mapped.pairs -o 9-merge-pairs/"+t+"/sort.pairs -m")   
for t in dirs2:
    os.system("mkdir -p 10-merge_pairs_hic/"+t)
    os.system("java -Xmx48000m  -Djava.awt.headless=true -jar juicer_tools_1.22.01.jar pre --threads 100 9-merge-pairs/"+p+"/"+p+".pairs 10-merge_pairs_hic/"+p+"/contact_map.hic GRCm38_p6.genome")
dirs3 = ["2500000", "1000000", "500000", "250000", "100000", "50000", "25000", "10000", "5000", "1000"]
for t in dirs2:
 for z in dirs3:
    os.system("mkdir -p 11-merge_cool/"+t)
    os.system("hicConvertFormat -m 10-merge_pairs_hic/"+t+"/contact_map.hic --inputFormat hic --outputFormat cool -o 11-merge_cool/"+t+"/contact_map.cool --resolutions "+z)
for t in dirs2:
     clr = cooler.Cooler('11-pairs_cool/' + t + '/contact_map.cool')
     bins = clr.bins()[:]
     bins['bin_id'] = bins.index + 1  
     bins[['chrom', 'start', 'end', 'bin_id']].to_csv(
         '11-pairs_cool/'+s+'/abs.bed',
         sep='\t',
         index=False,
         header=False
     )
for t in dirs2:
     clr = cooler.Cooler('11-pairs_cool/' + t + '/contact_map.cool')
     abs_bed = pd.read_csv('11-pairs_cool/' + t + '/abs.bed', sep='\t', header=None, names=['chrom', 'start', 'end', 'bin_id'])
     global_indices = abs_bed.index.values  
     local_ids = abs_bed['bin_id'].values  
     global_to_local = {g_idx: l_id for g_idx, l_id in zip(global_indices, local_ids)}
     target_global_indices = abs_bed.index.to_numpy()  
     with h5py.File(clr.filename, 'r') as h5:
         pixels = h5['pixels']
         bin1_global = pixels['bin1_id'][:]  
         bin2_global = pixels['bin2_id'][:]
     mask = np.isin(bin1_global, target_global_indices) & np.isin(bin2_global, target_global_indices)
     bin1_global_filtered = bin1_global[mask]
     bin2_global_filtered = bin2_global[mask]
     counts_filtered = counts[mask]
     bin1_local = np.array([global_to_local[g] for g in bin1_global_filtered])
     bin2_local = np.array([global_to_local[g] for g in bin2_global_filtered])
     with open('11-pairs_cool/' + t + '/matrix.txt', 'w') as f:
         for b1, b2, cnt in zip(bin1_local, bin2_local, counts_filtered):
             f.write(f"{b1}\t{b2}\t{cnt}\n")
for t in dirs2: 
 for z in dirs3:            
#Resolutions:  [2500000, 1000000, 500000, 250000, 100000, 50000, 25000, 10000, 5000, 1000]
    os.system("mkdir -p 12-dense_matrix/"+t+"/"+z)
    os.system("python sparseToDense.py -b 11-pairs_cool/"+t+"/abs5.bed -o 12-dense_matrix/"+t+"/"+z+" 11-pairs_cool/"+t+"/matrix5.txt --perchr")
           
for t in dirs2:
    os.system("bin/python HiC-Pro-3.1.0/scripts/ice --results_filename 11-pairs_cool/"+t+"/"+z+"-iced.matrix --filter_low_counts_perc 0.02 --filter_high_counts_perc 0 --max_iter 100 --eps 0.1 --remove-all-zeros-loci --output-bias 1 11-pairs_cool/"+t+"/matrix.txt")

#call TAD
chrname = []
for i in range(1,20):
    chrname.append("chr"+str(i))
chrname.append("chrX")
chrname.append("chrY")
chrname.append("chrM")
for t in dirs2:
 for z in dirs3:
  for e in chrname:
    os.system("mkdir -p OnTAD/"+z+"/"+t)
    os.system("./OnTAD-master/OnTAD 12-dense_matrix/"+z+"/"+t+"/"+e+"_matrix.txt -maxsz 400 -o OnTAD/"+z+"/"+t+"/"+e)
for t in dirs2:
 for z in dirs3:
    B=[]
    for chrom in chrname:
        f = open("OnTAD/"+z+"/"+t+"/chr"+chrom+".tad")
        lines=f.readlines()
        for i in range(1,len(lines)):
            line = lines[i].strip()
            sep_line = line.split("\t")
            B.append(["chr"+chrom,(int(sep_line[0])-1)*int(resolution),(int(sep_line[1])-1)*int(resolution),"chr"+chrom,(int(sep_line[0])-1)*int(resolution),(int(sep_line[1])-1)*int(resolution)])
        f.close()
    savetxt("OnTAD/"+z+"/"+t+"/OnTAD_juicer",B)
#call Insultion_score
for t in dirs2:
    os.system("mkdir -p TAD_Insulation/"+t)
    file_path2 = "12-dense_matrix/"+t+"/10000/"
    dirs4 = os.listdir(file_path2)
    for g in dirs4:
        os.system("perl crane-nature-2015-master/scripts/matrix2insulation.pl -i 12-dense_matrix/"+t+"/10000/"+g+" -is 500000 -ids 200000 -im mean -bmoe 3 -nt 0.1 -v")
        os.system("mv "+g.split(".")[0]+".is500001.ids200001.insulation TAD_Insulation/"+t+"/"+g.split(".")[0]+".is500001.ids200001.insulation")
        os.system("mv "+g.split(".")[0]+".is500001.ids200001.insulation.bedGraph TAD_Insulation/"+t+"/"+g.split(".")[0]+".is500001.ids200001.insulation.bedGraph")
        os.system("mv "+g.split(".")[0]+".is500001.ids200001.insulation.boundaries TAD_Insulation/"+t+"/"+g.split(".")[0]+".is500001.ids200001.insulation.boundaries")
        os.system("mv "+g.split(".")[0]+".is500001.ids200001.insulation.boundaries.bed TAD_Insulation/"+t+"/"+g.split(".")[0]+".is500001.ids200001.insulation.boundaries.bed")
#call DoD value
for t in dirs2:
 for z in dirs3:
    os.system("mkdir -p DoD/"+t)
    os.system("python mdknn.py -p 11-pairs_cool/"+t+"/contact_map_"+z+".cool -t OnTAD/"+t+"/OnTAD.txt -O DoD/"+t+"/DoD-value.txt -k 3 --ww 5 --pw 2")
#call loop
for s in dirs:
    os.system("mkdir -p hiccup_loop/"+s)
    os.system("java -jar juicer_tools_1.22.01.jar hiccups --cpu -k KR --threads 120 -r 10000 --ignore-sparsity  merge_pairs_hic/"+s+"/contact_map.hic hiccup_loop/"+s+"/example.hic.hiccups")
#Call deAA-enBB Data Processing Section
dirs = ["AvT","DvT"]
dirs = ["TOP10","TOP5","TOP1","all"]
for s in dirs:
    os.system("python process_CGme.py combine-"+s+"_Acom.csv  combine-"+s+"_Acom-mean.csv")
    os.system("python process_CGme.py combine-"+s+"_Bcom.csv  combine-"+s+"_Bcom-mean.csv")
    os.system("python process_CGme1.py combine-AvT_"+s+"com-mean.csv  combine-AvT_"+s+"com-meanvs.csv")
    os.system("python process_CGme1.py combine-DvT_"+s+"com-mean.csv  combine-DvT_"+s+"com-meanvs.csv")
    os.system("python merge_tops.py combine-"+s+"_Acom-meanvs.csv  combine-"+s+"_Bcom-meanvs.csv  CGme/"+s+"_ABcomTOP1-10") 
  for t in dirs1:  
    os.system("python process_contact_log.py -i "+t+"/deAA_500kb_"+s+".bed  -o "+t+"/deAA_500kb_"+s+"-log.csv")
    os.system("python process_contact_log.py -i "+t+"/enBB_500kb_"+s+".bed  -o "+t+"/enBB_500kb_"+s+"-log.csv")  

os.system("mkdir -p combine_boxplot_contact-log/tendency/")
process1 = []
process2 = []
process1.append(["group","sample","value"])
process2.append(["group","sample","value"])
dirs1 = ["deAA","enBB"]
for z in dirs1:
        with open("TOP5/" + z +"_500kb_AvT-log.csv") as f:
            lines = f.readlines()
            for i in range(1,len(lines)):
                line = lines[i].strip()
                sep_line = line.split(',')
                if sep_line[6] != "."  :
                    process1.append([z,"5%",sep_line[6]])

for z in dirs1:
        with open("TOP10/" + z +"_500kb_AvT-log.csv") as f:
            lines = f.readlines()
            for i in range(1,len(lines)):
                line = lines[i].strip()
                sep_line = line.split(',')
                if sep_line[6] != "."  :
                    process1.append([z,"10%",sep_line[6]])

for z in dirs1:
        with open("all/" + z +"_500kb_AvT-log.csv") as f:
            lines = f.readlines()
            for i in range(1,len(lines)):
                line = lines[i].strip()
                sep_line = line.split(',')
                if sep_line[6] != "."  :
                    process1.append([z,"all",sep_line[6]])

savetxt("combine_boxplot_contact-log/tendency/process_fold-AvT.csv",process1)

for z in dirs1:
        with open("TOP5/" + z +"_500kb_DvT-log.csv") as f:
            lines = f.readlines()
            for i in range(1,len(lines)):
                line = lines[i].strip()
                sep_line = line.split(',')
                if sep_line[6] != "."  :
                    process2.append([z,"5%",sep_line[6]])

for z in dirs1:
        with open("TOP10/" + z +"_500kb_DvT-log.csv") as f:
            lines = f.readlines()
            for i in range(1,len(lines)):
                line = lines[i].strip()
                sep_line = line.split(',')
                if sep_line[6] != "."  :
                    process2.append([z,"10%",sep_line[6]])

for z in dirs1:
        with open("all/" + z +"_500kb_DvT-log.csv") as f:
            lines = f.readlines()
            for i in range(1,len(lines)):
                line = lines[i].strip()
                sep_line = line.split(',')
                if sep_line[6] != "."  :
                    process2.append([z,"all",sep_line[6]])                    

savetxt("combine_boxplot_contact-log/tendency/process_fold-DvT.csv",process2)

###sparseToDense.py
# coding=utf-8 
#! /usr/bin/env python

import sys
import numpy as np
import os
from iced import io
from scipy import sparse

def load_bed(filename):
    '''
    Load a BED file using numpy

    Parameters
    ----------
    filename : str,
        path to the file to load. The file should be a bed file

    Returns
    ------
    data : the tree first columns of the BED file (chromosome, start, end)

    '''
    data = np.genfromtxt(filename, dtype='str')
    return data[:,:3]

def load_lengths_perchr(filename, add_name=True):
    """
    Fast loading of the bed files

    Parameters
    ----------
    filename : str,
        path to the file to load. The file should be a bed file

    Returns
    -------
    lengths : the lengths of each chromosomes
    """
    data = np.loadtxt(filename, dtype="str")
    u, idx = np.unique(data[:, 0], return_index=True)
    lengths = [(data[:, 0] == i).sum() for i in u[np.argsort(idx)]]
    if add_name:
        return (np.array(lengths), u[np.argsort(idx)])
    else:
        return np.array(lengths)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("filename")
    parser.add_argument("-b", "--bins", help="BED file with bins coordinates. If provided the chromosome lengths are used to define the output matrix size")
    parser.add_argument("-g", "--org", help="Reference genome. Used if --ins is specified", default='org')

    parser.add_argument("-d", "--di", help="If specified the output matrix is formatted for Dixon et al. TADs calling (directionality index). In this case --bins is required", action='store_true')
    parser.add_argument("-i", "--ins", help="If specified the output matrix is formatted for Crane et al. TADs calling (insulation score). In this case --bins is required", action='store_true')
    parser.add_argument("-c", "--perchr", help="If specified intrachromosomal maps are written per chromosome as individual dense matrices. In this case, --bins must also be specified", action='store_true')
    parser.add_argument("-o", "--output", help="Output filename")

    args = parser.parse_args()

    if args.di is True and args.bins is None:
        print ("--bins parameter is required when --di is specified")
        sys.exit(1)

    if args.ins is True and args.bins is None:
        print ("--bins parameter is required when --is is specified")
        sys.exit(1)

    if args.perchr is True and args.bins is None:
        print ("--bins parameter is required when --perchr is specified")
        sys.exit(1)
    
    ## bin option
    if args.bins is not None:
        chr_lengths = load_lengths_perchr(args.bins)
        lengths = chr_lengths[0]
        chrnames = chr_lengths[1]
    else:
        lengths = None

    ## Load counts in sparse format
    counts = io.load_counts(args.filename, lengths=lengths)

    ## transform to integer if possible
    if counts.data[0].is_integer():
        counts.data = counts.data.astype(int)
    
    ## di/is option
    if args.di is True or args.ins is True:
        bins = load_bed(args.bins)
        if len(bins) != counts.shape[1]:
            print ("Error -  number of rows in BED and matrix files are not equal")
            sys.exit(1)

    if args.ins is True:
        def myfunc( x, idx, org):
            return "bin" + str(idx) + "|" + org + "|" + x[0] + ":" + x[1] + "-" + x[2]
        bins_ins = np.array([myfunc(v, i, args.org) for i,v in enumerate(bins)])
        bins_ins = bins_ins.reshape(len(bins_ins), 1)
        
    ## Genome-wide dense matrix
    if args.perchr is False:
        counts = counts.toarray().astype(float)  # 添加.astype(float)
        counts = counts + counts.T
        counts[np.diag_indices_from(counts)] /= 2
        counts = np.round(counts, 3)

        ## Output name for save
        if args.output is None:
            output_name = os.path.basename(args.filename)
            output_name = output_name.replace(".matrix", "_dense.matrix")
        else:
            output_name = args.output
        
        if args.di is True:
            counts = np.hstack((bins, counts))
        elif args.ins is True:
            ## add col header
            counts = np.hstack((bins_ins, counts))
            ## add row header
            counts = np.vstack((np.insert(bins_ins, 0, ''), counts))
            
        ## Save
        np.savetxt(output_name, counts, '%s', delimiter="\t")
        
    ## Per chromosome matrices
    else:
        ## indexes of intra chrom maps
        lc = np.concatenate([np.array([0]), lengths.cumsum()])

        for i in range(1, len(lc)):
            print (str(chrnames[i-1]) + "...")
            idxintra = np.where(((counts.row >= lc[i-1]) & (counts.row<lc[i])) & ((counts.col>=lc[i-1]) & (counts.col<lc[i])))[0]
         
            ## Subset the counts array and rescale the index based on cumulative lengths
            counts_perchr = sparse.coo_matrix((counts.data[idxintra], (counts.row[idxintra] - lc[i-1], counts.col[idxintra] - lc[i-1])), shape=(lengths[i-1], lengths[i-1]))
            counts_perchr = counts_perchr.toarray().astype(float)  # 添加.astype(float)
            counts_perchr = counts_perchr + counts_perchr.T
            counts_perchr[np.diag_indices_from(counts_perchr)] /= 2
            counts_perchr = np.round(counts_perchr, 3)
            
            ## Output name for save
            if args.output is None:
                output_name = os.path.basename(args.filename)
                output_name = output_name.replace(".matrix", "_" + str(chrnames[i-1]) + "_dense.matrix")
            else:
                output_name = args.output +"/"+ str(chrnames[i-1]) + ".matrix"
        
            if args.di is True:
                counts_perchr = np.hstack((bins[np.where(bins==str(chrnames[i-1]))[0]], counts_perchr))
            elif args.ins is True:
                ## add col header
                counts_perchr = np.hstack((bins_ins[np.where(bins==str(chrnames[i-1]))[0]], counts_perchr))
                ## add row header
                counts_perchr = np.vstack((np.insert(bins_ins[np.where(bins==str(chrnames[i-1]))[0]], 0, ''), counts_perchr))

            ## Save
            np.savetxt(output_name, counts_perchr, '%s', delimiter="\t")
###end 
###mdknn.py
import os, argparse, sys, logging, logging.handlers
import cooler
import numpy as np
import pandas as pd
from tqdm import tqdm
from statsmodels.stats.multitest import multipletests
from scipy.stats import poisson, itemfreq
from scipy.stats import ks_2samp
import scipy.special as special
from scipy.interpolate import interp1d, splrep, splev
from sklearn import cluster
from sklearn.neighbors import KDTree


## Customize the logger
log = logging.getLogger(__name__)


def load_TAD(path):
    """ Load TAD file.

    TAD file are tab splited file,
    which have at least 3 columns: ['chr', 'start', 'end']

    Parameters
    ----------
    path : str
        Path to TAD file.

    Return
    ------
    df : pandas.DataFrame
    """
    import pandas as pd
    df = pd.read_csv(path, sep='\t', header=None)
    df = df.iloc[:, :3]
    df.columns = ['chr', 'start', 'end']
    df['chr'] = df['chr'].astype('str')
    if df.shape[0] > 0 and not df.iloc[0, 0].startswith('chr'):
        df['chr'] = 'chr' + df['chr']
    return df


def manipulation(matrix, start = 0):
    """Remove gaps of the original interaction matrix.
    
    Parameters
    ----------
    matrix : numpy.ndarray, (ndim = 2)
        Interaction matrix.
    
    start : int
        The begining of the region. (Default: 0)
    
    Returns
    -------
    newM : numpy.ndarray, (ndim = 2)
        The gap-removed matrix.
    
    convert : list
        The first element is the index map from *newM* to *matrix*, and
        the second element records the length of *matrix*.
    
    Examples
    --------
    >>> import numpy as np
    >>> from mdknn import manipulation
    >>> matrix = np.random.rand(4, 4)
    >>> matrix[1,:] = 0; matrix[:,1] = 0
    >>> print matrix
    [[ 0.24822414  0.          0.07782508  0.01812965]
     [ 0.          0.          0.          0.        ]
     [ 0.93870151  0.          0.21986474  0.20462965]
     [ 0.13022712  0.          0.78674168  0.77068304]]
    
    >>> newM, convert = manipulation(matrix)
    >>> print newM
    [[ 0.24822414  0.07782508  0.01812965]
     [ 0.93870151  0.21986474  0.20462965]
     [ 0.13022712  0.78674168  0.77068304]]
    
    >>> print convert
    [{0: 0, 1: 2, 2: 3}, 4]

    """
    mask = matrix.sum(axis = 0) == 0
    index = list(np.where(mask)[0])
    # Remove vacant rows
    temp = np.delete(matrix, index, 0)
    # Vacant columns
    newM = np.delete(temp, index, 1)
    mapidx = dict(zip(np.arange(len(newM)),
                      np.where(np.logical_not(mask))[0] + start))
    convert = [mapidx, matrix.shape[0]]
    
    return newM, convert


def _fitting(x, y):
    
    ## Linear Spline
    ip = interp1d(x, y)
    # Downsample the data evenly
    times = np.arange(2, 4)
    scheck = x.size / times
    snum = scheck[scheck > 6][-1] if (scheck > 6).sum() > 0 else x.size
    snum = int(snum)
    xi = np.linspace(x.min(), x.max(), snum)
    yi = ip(xi)
    
    ## B-spline
    tcl = splrep(xi, yi)
    ys = splev(x, tcl)
    
    # Finite differences
    dy1 = np.gradient(ys)
    
    ## Unstable region
    m = (dy1[1:] >= 0) & (dy1[:-1] <= 0)
    if len(np.where(m)[0]) != 0:
        i = np.where(m)[0][0]
        ys[x > x[i]] = ys[i]
    
    return ys


class Core(object):
    """
    Interaction analysis at TAD level.
    
    High IFs off the diagonal region can be identified using
    :py:meth:`Core.longrange`. :py:meth:`Core.DBSCAN`
    performs a density-based clustering algorithm to detect aggregation patterns
    in those IFs. Furthermore, two structural features, called AP
    (Aggregation Preference) and Coverage in our original research, can be
    calculated by :py:meth:`Core.gdensity` and
    :py:meth:`Core.totalCover` respectively.
    
    Parameters
    ----------
    matrix : numpy.ndarray, (ndim = 2)
        Interaction matrix of a TAD.

    k : int, optional
        The number of nearest neighbors for calculate MDKNN. default 3.

    left : int, optional
        Starting point of TAD. For example, if the bin size is 10kb,
        ``left = 50`` means position 500000(bp) on the genome.
    
    Attributes
    ----------
    newM : numpy.ndarray, (ndim = 2)
        Gap-free interaction matrix.
    
    convert : list
        Information required for converting *newM* to *matrix*.
    
    cEM : numpy.ndarray, (ndim = 2)
        Expected interaction matrix. An upper triangular matrix. Value in each
        entry will be used to construct a Poisson Model for statistical
        significance calculation.
    
    fE : numpy.ndarray, (ndim = 2)
        An upper triangular matrix. Each entry represents the fold enrichment
        of corresponding observed interaction frequency.
    
    Ps : numpy.ndarray, (ndim = 2)
        An upper triangular matrix. Value in each entry indicates the p-value
        under corresponding Poisson Model.
    
    pos : numpy.ndarray, (shape = (N, 2))
        Coordinates of the selected IFs in *newM*.

    mean_dist_all : numpy.ndarray, (ndim = 1)
        Mean distance of center to k nearest neighbors of all pos.

    mean_dist : numpy.ndarray, (ndim = 1)
        Mean value of mean_dist_all.

    """
    def __init__(self, matrix, k=3, left = 0):
        matrix[np.isnan(matrix)] = 0
        self.k = k

        self.matrix = matrix

        # rescale matrix
        nonzero = matrix[matrix.nonzero()]
        if np.median(nonzero) < 1:
            min_nonzero = nonzero.min()
            scale = 1 / min_nonzero
            matrix = matrix * scale
        
        # Manipulation, remove vacant rows and columns
        self.newM, self.convert = manipulation(matrix, left)
        self._convert = np.array(list(self.convert[0].values()))
        
        ## Determine proper off-diagonal level
        Len = self.newM.shape[0]
        idiag = np.arange(0, Len)
        iIFs = []
        for i in idiag:
            temp = np.diagonal(self.newM, offset = i)
            iIFs.append(temp.mean())
        iIFs = np.array(iIFs)
        
        idx = np.where(iIFs > 0)[0][0]
        
        self._start = idx
        IFs = iIFs[idx:]
        diag = idiag[idx:]
        
        self._Ed = _fitting(diag, IFs)
        
    def longrange(self, pw = 2, ww = 5, top = 0.7, ratio = 0.05):
        """
        Select statistically significant interactions of the TAD. Both
        genomic distance and local interaction background are taken into
        account.
        
        Parameters
        ----------
        pw : int
            Width of the peak region. Default: 2
        
        ww : int
            Width of the donut. Default: 5
        
        top : float, [0.5, 1]
            Parameter for noisy interaction filtering. Default: 0.7
        
        ratio : float, [0.01, 0.1]
            Specifies the sample size of significant interactions.
            Default: 0.05
        
        Notes
        -----
        *pw* and *ww* are sensitive to data resolution. It performs well
        when we set *pw* to 4 and *ww* to 7 at 5 kb, and (2, 5) at 10 kb. [1]_
        
        References
        ----------
        .. [1] Rao, S.S., Huntley, M.H., Durand, N.C. et al. A 3D map of the
           human genome at kilobase resolution reveals principles of chromatin
           looping. Cell, 2014, 159: 1665-1680.
        
        """
        dim = self.newM.shape[0]
        
        ps = 2 * pw + 1 # Peak Size
        ws = 2 * ww + 1 # Initial window size
        bs = 2 * pw + 1 # B -- Blurry
        
        start = ww if (ww > self._start) else self._start
        # Upper triangular matrix
        upper = np.triu(self.newM, k = start)
        bUpper = np.triu(self.newM, k = 0)
        
        # Expanded Matrix
        expM = np.zeros((dim + ww*2, dim + ww*2))
        expBM = np.zeros((dim + ww*2, dim + ww*2))
        expM[ww:-ww, ww:-ww] = upper
        expBM[ww:-ww, ww:-ww] = bUpper
        
        tm = np.all((expBM == 0), axis = 0)
        Mask = np.zeros((dim + ww*2, dim + ww*2), dtype = bool)
        Mask[:,tm] = True
        Mask[tm,:] = True
        expCM = np.ones_like(expM, dtype = int)
        expCM[Mask] = 0
        
        ## Expected matrix
        EM_idx = np.triu_indices(dim, k = start)
        EM_value = self._Ed[EM_idx[1] - EM_idx[0] - self._start]
        EM = np.zeros((dim, dim))
        EM[EM_idx] = EM_value
        ## Expanded Expected Matrix
        expEM = np.zeros((dim + ww*2, dim + ww*2))
        expEM[ww:-ww, ww:-ww] = EM
        
        ## Construct pool of matrices for speed
        # Window
        OPool_w = {}
        EPool_w = {}
        ss = range(ws)
        for i in ss:
            for j in ss:
                OPool_w[(i,j)] = expM[i:(dim+i), j:(dim+j)]
                EPool_w[(i,j)] = expEM[i:(dim+i), j:(dim+j)]
        # Peak
        OPool_p = {}
        EPool_p = {}
        ss = range(ww-pw, ps+ww-pw)
        for i in ss:
            for j in ss:
                OPool_p[(i,j)] = expM[i:(dim+i), j:(dim+j)]
                EPool_p[(i,j)] = expEM[i:(dim+i), j:(dim+j)]
        
        # For Blurry Matrix
        OPool_b = {}
        OPool_bc = {}
        ss = range(ww-pw, bs+ww-pw)
        for i in ss:
            for j in ss:
                OPool_b[(i,j)] = expBM[i:(dim+i), j:(dim+j)]
                OPool_bc[(i,j)] = expCM[i:(dim+i), j:(dim+j)]
        
        ## Background Strength  --> Background Ratio
        bS = np.zeros((dim, dim))
        bE = np.zeros((dim, dim))
        for w in OPool_w:
            if (w[0] != ww) and (w[1] != ww):
                bS += OPool_w[w]
                bE += EPool_w[w]
        for p in OPool_p:
            if (p[0] != ww) and (p[1] != ww):
                bS -= OPool_p[p]
                bE -= EPool_p[p]
                
        bE[bE==0] = 1
        bR = bS / bE
        
        ## Corrected Expected Matrix
        cEM = EM * bR
        self.cEM = cEM
        
        ## Contruct the Blurry Matrix
        BM = np.zeros((dim, dim))
        CM = np.zeros((dim, dim), dtype = int)
        
        for b in OPool_b:
            BM += OPool_b[b]
            CM += OPool_bc[b]
        
        mBM = np.zeros_like(BM)
        Mask = CM != 0
        mBM[Mask] = BM[Mask] / CM[Mask]
        
        ## Fold Enrichments
        self.fE = np.zeros_like(self.cEM)
        mask = self.cEM != 0
        self.fE[mask] = upper[mask] / self.cEM[mask]
        
        ## Poisson Models
        Poisses = poisson(cEM)
        Ps = 1 - Poisses.cdf(upper)
        self.Ps = Ps
        rmBM = mBM[EM_idx] # Raveled array
        # Only consider the top x%
        top_idx = np.argsort(rmBM)[np.int(np.floor((1-top)*rmBM.size)):]
        # The most significant ones
        rPs = Ps[EM_idx][top_idx]
        Rnan = np.logical_not(np.isnan(rPs)) # Remove any invalid entry
        RrPs = rPs[Rnan]
        Np = np.int(np.ceil(ratio/top*RrPs.size))
        sig_idx = np.argsort(RrPs)[:Np]
        if sig_idx.size > 0:
            self.pos = np.r_['1,2,0', EM_idx[0][top_idx][Rnan][sig_idx], EM_idx[1][top_idx][Rnan][sig_idx]]
            self._pos = self.pos
            self.pos = self.convertPos(self.pos)
        else:
            self.pos = np.array([])
            
        self.Np = len(self.pos)
        self._area = EM_idx[0].size

    def pos2range(self, tad_chrom, tad_start, tad_end, binsize):
        """
        Convert longrange pos to it's genome range.
        """
        import pandas as pd
        df = pd.DataFrame(self.pos, columns=['bin1_id', 'bin2_id'])
        def to_range(bin_ids):
            start = tad_start + binsize * bin_ids
            end = start + binsize
            range_ = tad_chrom + ":" + start.astype('str') + "-" + end.astype('str')
            return range_
        df['tad_range'] = "{}:{}-{}".format(tad_chrom, tad_start, tad_end)
        df['bin1_range'] = to_range(df['bin1_id'])
        df['bin2_range'] = to_range(df['bin2_id'])
        return df
        
    def convertMatrix(self, M):
        """
        Convert an internal gap-free matrix(e.g., newM, cEM, fE, and Ps)
        into a new matrix with the same shape as the original interaction
        matrix by using the recorded index map(see the *convert* attribute).
        """
        idx = sorted(self.convert[0].values())
        newM = np.zeros((self.convert[1], self.convert[1]), dtype=M.dtype)
        y,x = np.meshgrid(idx, idx)
        newM[x,y] = M
            
        return newM

    def convertPos(self, pos):
        """
        Convert the coordinate of the points in the gap-free matrix
        into the coordinate in the original matrix.
        """
        new_x = self._convert[pos[:, 0]]
        new_y = self._convert[pos[:, 1]]
        new_pos = np.c_[new_x, new_y]
        return new_pos

    def MDKNN(self):
        """Cauculate MDKNN(Mean Distance of k Nearest Neighbors) of selected interactions.
        KD Tree is used for speed up nearest neighbor searching.

        See Also
        --------
        sklearn.neighbors.KDTree : an implementation of KDTree.
        """
        k = self.k
        if self.Np < k + 5: # Lower bound for input
            self.mean_dist = np.nan
            self.mean_dist_all = np.nan
            self.AP = np.nan
            self.local_ap = np.nan
            return
        
        self._kdtree = KDTree(self.pos)
        dist, ind = self._kdtree.query(self.pos, k=k+1)
        self._DKNN = dist[:, 1:]
        self._KNN = ind[:, 1:]

        self.mean_dist_all = self._DKNN.mean(axis=1)
        self.mean_dist = self.mean_dist_all.mean()
        #self.DoD = 1 - (1 / self.mean_dist_all).mean()
        self.DoD = self.mean_dist


class Compare(object):
    """Compare 2 sample, calculate the p-value and the difference(sample2 - sample1) of MDKNN.
    Statistical test using the two-sided Kolmogorov-Smirnov Test on 2 samples.

    Parameters
    ----------
    core1 : `Core`
        Core of sample1.

    core2 : `Core`
        Core of sample2.

    """
    def __init__(self, core1, core2):
        self.core1 = core1
        self.core2 = core2

    def compare(self):
        """
        Perform two sample KS-Test calculate p-value.

        See Also
        --------
        scipy.stats.ks_2samp : an implementation of KS-Test
        """
        dist1 = self.core1.mean_dist_all
        dist2 = self.core2.mean_dist_all
        D, pvalue = ks_2samp(dist1, dist2)
        diff = dist2.mean() - dist1.mean()
        self.D = D
        self.pvalue = pvalue
        self.diff = diff


def getmatrix(inter, l_bin, r_bin):
    """Extract regional interaction data and place it into a matrix.
    
    Parameters
    ----------
    inter : numpy structured array
        Three fields are required, "bin1", "bin2" and "IF", data types of
        which are int, int and float, respectively.
    
    l_bin : int
        Left bin index of the region.
        
    r_bin : int
        Right bin index of the region.
        
    Returns
    -------
    inter_matrix : numpy.ndarray
        The value of each entry is the interaction frequency between
        corresponding two bins.
        
    """
    # Construct a matrix
    inter_matrix = np.zeros((r_bin - l_bin, r_bin - l_bin), dtype = float)
    # Extract the regional data
    mask = (inter['bin1'] >= l_bin) & (inter['bin1'] < r_bin) & \
           (inter['bin2'] >= l_bin) & (inter['bin2'] < r_bin)
    inter_extract = inter[mask]
    
    # Fill the matrix
    for i in inter_extract:
        # Off-diagonal parts
        if i['bin1'] != i['bin2']:
            inter_matrix[i['bin1'] - l_bin][i['bin2'] - l_bin] += i['IF']
            inter_matrix[i['bin2'] - l_bin][i['bin1'] - l_bin] += i['IF']
        else:
            # Diagonal part
            inter_matrix[i['bin1'] - l_bin][i['bin2'] - l_bin] += i['IF']
    
    return inter_matrix

def getargs():
    ## Construct an ArgumentParser object for command-line arguments
    parser = argparse.ArgumentParser(usage = '%(prog)s [options]\n\n'
                                     'MDKNN -- Mean Distance of k Nearest Neighbors',
                                    formatter_class = argparse.ArgumentDefaultsHelpFormatter)

    # Output
    parser.add_argument('-O', '--output',
                        help = 'Output file name.')

    ## Argument Groups
    group_1 = parser.add_argument_group(title = 'Relate to the input')
    group_1.add_argument('-p', '--path', default = '.',
                         help = 'Path to the cool URI')
    group_1.add_argument('-p2', '--path-2',
                         help = 'Path to the cool URI')
    group_1.add_argument('-t', '--tad-file', help = 'Path to the TAD file.')
    group_1.add_argument('--out-long-range', help = 'Output the position of long-range points.')

    ## About the algorithm
    group_3 = parser.add_argument_group(title='Feature calculation')
    group_3.add_argument('-k', type = int, default = 3, help = 'Number of nearest neighbors.')
    group_3.add_argument('--pw', type = int, default = 2, help = '''Width of the interaction
                         region surrounding the peak. According to experience, we set it
                         to 1 at 20 kb, 2 at 10 kb, and 4 at 5 kb.''')
    group_3.add_argument('--ww', type = int, default = 5, help = '''Width of the donut region
                         Set it to 3 at 20 kb, 5 at 10 kb, and 7 at 5 kb.''')
    group_3.add_argument('--top', type = float, default = 0.7, help = 'Parameter for noisy '
                         'interaction filtering. By default, 30 percent noisy interactions'
                         ' will be eliminated.')
    group_3.add_argument('--ratio', type = float, default = 0.05, help = 'Specifies the sample'
                         ' ratio of significant interactions for TAD.')
    group_3.add_argument('--gap', type = float, default = 0.2, help = 'Maximum gap ratio.')
    
    ## Parse the command-line arguments
    commands = sys.argv[1:]
    if not commands:
        commands.append('-h')
    args = parser.parse_args(commands)
    
    return args, commands


def get_gap_ratio(matrix):
    matrix[np.isnan(matrix)] = 0
    newM, _ = manipulation(matrix)
    if len(matrix) > 0:
        # Ratio of Gaps (Vacant Rows or Columns)
        gaps = 1 - len(newM) / len(matrix)
    else:
        gaps = 1.0
    return newM, gaps


## Pipeline
def pipe(args, logger):
    """The Main pipeline for MDKNN.
    """
    ## Logging for argument setting
    arglist = ['# ARGUMENT LIST:',
               '# output file name = {0}'.format(args.output),
               '# Hi-C path = {0}'.format(args.path),
               '# TAD source file = {0}'.format(args.tad_file),
               '# Peak window width = {0}'.format(args.pw),
               '# Donut width = {0}'.format(args.ww),
               '# Noise filtering ratio = {0}'.format((1 - args.top)),
               '# Significant interaction ratio = {0}'.format(args.ratio),
               '# Maximum gap ratio = {0}'.format(args.gap)]
    
    argtxt = '\n'.join(arglist)
    logger.info('\n' + argtxt)
             
    logger.info('Read Hi-C data ...')
    cool = cooler.Cooler(args.path)

    # Load External TAD File, Columns 0,1,2
    logger.info('Read external TAD data ...')

    TADs = load_TAD(args.tad_file)
    
    # Header
    header = ['ChromID', 'Start', 'End', 'DoD', 'Gap-Ratio']
    out_rows = []

    if args.out_long_range:
        # Output long range positions
        long_range_pos = []

    logger.info('Calculate feature for each TAD ...')
    for i, row in tqdm(TADs.iterrows(), total=TADs.shape[0]):
        chr_, start, end = row.chr, row.start, row.end

        # Interaction Matrix
        balance = 'weight' in cool.bins().keys()
        try:
            matrix = cool.matrix(balance=balance, sparse=False)\
                       .fetch((chr_, start, min(end, cool.chromsizes[chr_])))
        except KeyError:
            if chr_.startswith('chr'):
                chr_ = chr_[3:]
            else:
                chr_ = 'chr'+chr_
            matrix = cool.matrix(balance=balance, sparse=False)\
                       .fetch((chr_, start, min(end, cool.chromsizes[chr_])))

        newM, gaps = get_gap_ratio(matrix)
        if (gaps < args.gap) and (newM.shape[0] > (args.ww * 2 + 1)):
            core = Core(matrix, k=args.k)
            # Extract Long-Range Interactions
            core.longrange(pw=args.pw, ww=args.ww, top=args.top, ratio=args.ratio)
            # Feature
            core.MDKNN()

            # Line by Line
            if core.mean_dist_all is not np.nan:
                o_row = [chr_, start, end, core.DoD, gaps]
            else:
                o_row = [chr_, start, end, np.nan, gaps]

            if args.out_long_range:
                df = core.pos2range(chr_, start, end, cool.binsize)
                long_range_pos.append(df)
        else:
            # Bad Domain!
            o_row = [chr_, start, end, np.nan, gaps]
        out_rows.append(o_row)
    logger.info('Done!')
    out_df = pd.DataFrame(out_rows)
    out_df.columns = header

    if args.out_long_range:
        logger.info("Write long-range point positions to %s ...", args.out_long_range)
        long_range_pos_df = pd.concat(long_range_pos)
        long_range_pos_df.to_csv(args.out_long_range, sep="\t", index=False)

    logger.info('Write results to %s ...', args.output)
    out_df.to_csv(args.output, na_rep='NA', sep='\t', index=False)
    logger.info('Done!\n')


def pipe_compare(args, logger):
    ## Logging for argument setting
    arglist = ['# ARGUMENT LIST:',
               '# output file name = {0}'.format(args.output),
               '# Comparision mode: True',
               '# Hi-C path 1 = {0}'.format(args.path),
               '# Hi-C path 2 = {0}'.format(args.path_2),
               '# TAD source file = {0}'.format(args.tad_file),
               '# Peak window width = {0}'.format(args.pw),
               '# Donut width = {0}'.format(args.ww),
               '# Noise filtering ratio = {0}'.format((1 - args.top)),
               '# Significant interaction ratio = {0}'.format(args.ratio),
               '# Maximum gap ratio = {0}'.format(args.gap)]

    argtxt = '\n'.join(arglist)
    logger.info('\n' + argtxt)

    logger.info('Read Hi-C data ...')
    cool_1 = cooler.Cooler(args.path)
    cool_2 = cooler.Cooler(args.path_2)
    assert cool_1.binsize == cool_2.binsize, "cooler1 and cooler2's binsize must same."

    # Load External TAD File, Columns 0,1,2
    logger.info('Read external TAD data ...')
    TADs = load_TAD(args.tad_file)

    out_rows = []
    # Header
    header = ['ChromID', 'Start', 'End', 'DoD1', 'DoD2', 'D', 'p-value', 'padj', 'Gap-Ratio-1', 'Gap-Ratio-2']

    if args.out_long_range:
        # Output long range positions
        long_range_pos = []

    logger.info('Calculate feature for each TAD ...')
    for i, row in tqdm(TADs.iterrows(), total=TADs.shape[0]):
        chr_, start, end = row.chr, row.start, row.end

        # Interaction Matrix
        balance = 'weight' in cool_1.bins().keys()
        try:
            matrix_1 = cool_1.matrix(balance=balance,  sparse=False)\
                       .fetch((chr_, start, min(end, cool_1.chromsizes[chr_])))
        except KeyError:
            if chr_.startswith('chr'):
                chr_ = chr_[3:]
            else:
                chr_ = 'chr'+chr_
            matrix_1 = cool_1.matrix(balance=balance,  sparse=False)\
                       .fetch((chr_, start, min(end, cool_1.chromsizes[chr_])))
        balance = 'weight' in cool_2.bins().keys()
        matrix_2 = cool_2.matrix(balance=balance,  sparse=False)\
                   .fetch((chr_, start, min(end, cool_2.chromsizes[chr_])))

        newM_1, gaps_1 = get_gap_ratio(matrix_1)
        newM_2, gaps_2 = get_gap_ratio(matrix_2)
            
        if (gaps_1 < args.gap) and (newM_1.shape[0] > (args.ww * 2 + 1)) and \
           (gaps_2 < args.gap) and (newM_2.shape[0] > (args.ww * 2 + 1)):

            core_1 = Core(matrix_1, k=args.k)
            core_1.longrange(pw = args.pw, ww = args.ww, top = args.top, ratio = args.ratio)
            core_1.MDKNN()

            core_2 = Core(matrix_2, k=args.k)
            core_2.longrange(pw = args.pw, ww = args.ww, top = args.top, ratio = args.ratio)
            core_2.MDKNN()
            comp = Compare(core_1, core_2)

            if args.out_long_range:
                df1 = core_1.pos2range(chr_, start, end, cool_1.binsize)
                df2 = core_2.pos2range(chr_, start, end, cool_2.binsize)
                tad_ = df1.pop('tad_range'); df2.pop('tad_range')
                df1.add_prefix('sample1_'); df2.add_prefix('sample2_')
                df = pd.concat([df1, df2, tad_], axis=1)
                long_range_pos.append(df)

            if (core_1.mean_dist_all is np.nan) or (core_2.mean_dist_all is np.nan):
                # Bad Domain!
                o_row = [chr_, start, end, np.nan, np.nan, np.nan, np.nan, np.nan, gaps_1, gaps_2]
            else:
                comp.compare()
                pvalue, D = comp.pvalue, comp.D
                o_row = [chr_, start, end, core_1.DoD, core_2.DoD, D, pvalue, np.nan, gaps_1, gaps_2]
        else:
            # Bad Domain!
            o_row = [chr_, start, end, np.nan, np.nan, np.nan, np.nan, np.nan, gaps_1, gaps_2]
            
        out_rows.append(o_row)
    
    out_df = pd.DataFrame(out_rows)
    out_df.columns = header

    logger.info("Perform multiple test correction with fdr_bh method.")
    pvals = out_df['p-value']
    pvals_ = pvals[~pvals.isna()]
    _, padjs, _, _ = multipletests(pvals_, method='fdr_bh')
    out_df.loc[pvals_.index, 'padj'] = padjs

    logger.info('Done!')
    logger.info('Write results to %s ...', args.output)
    out_df.to_csv(args.output, sep='\t', na_rep='NA', index=False)

    if args.out_long_range:
        logger.info("Write long-range point positions to %s ...", args.out_long_range)
        long_range_pos_df = pd.concat(long_range_pos)
        long_range_pos_df.to_csv(args.out_long_range, sep="\t", index=False)

    logger.info('Done!\n')


def main():
    # Parse Arguments
    args, commands = getargs()
    # Improve the performance if you don't want to run it
    if commands[0] not in ['-h', '-v', '--help', '--version']:
        ## Root Logger Configuration
        logger = logging.getLogger()
        logger.setLevel(10)
        console = logging.StreamHandler()
        filehandler = logging.handlers.RotatingFileHandler('mdknn.log',
                                                           maxBytes = 30000,
                                                           backupCount = 5)
        # Set level for Handlers
        console.setLevel('INFO')
        filehandler.setLevel('DEBUG')
        # Customizing Formatter
        formatter = logging.Formatter(fmt = '%(name)-14s %(levelname)-7s @ %(asctime)s: %(message)s',
                                      datefmt = '%m/%d/%y %H:%M:%S')
        ## Unified Formatter
        console.setFormatter(formatter)
        filehandler.setFormatter(formatter)
        # Add Handlers
        logger.addHandler(console)
        logger.addHandler(filehandler)

        # compare 2 sample or not
        comparision = False
        if args.path_2:
            comparision = True

        if comparision:
            pipe_compare(args, logger)
        else:
            pipe(args, logger)


if __name__ == '__main__':
    main()
###end
###process_CGme.py
import pandas as pd
import sys
def process_cpgme(input_file, output_file):
    try:
        # Read the CSV file
        df = pd.read_csv(input_file)
        
        # Check if all required columns are present
        required_columns = ['chr', 'start', 'end', 'sample', 'CpGme']
        for col in required_columns:
            if col not in df.columns:
                raise ValueError(f"Missing required column in input file: {col}")
        
        # Group by chr, start, end, sample and calculate sum of CpGme divided by 1000
        grouped = df.groupby(['chr', 'start', 'end', 'sample'])['CpGme'].sum().reset_index()
        grouped['CpGme1'] = grouped['CpGme'] / 1000
        
        # Keep only the required columns
        result_df = grouped[['chr', 'start', 'end', 'sample', 'CpGme1']]
        
        # Verify uniqueness
        unique_check = result_df.duplicated(subset=['chr', 'start', 'end', 'sample']).any()
        if unique_check:
            print("Warning: There are still duplicate rows after grouping, which indicates that the Pandas grouping operation did not work as expected.")
        
        # Save the result to a new CSV file
        result_df.to_csv(output_file, index=False)
        
        print(f"Processing completed. Results have been saved to {output_file}")
        print(f"The output file contains {len(result_df)} rows, and all combinations of chr, start, end, and sample are unique.")
        
    except FileNotFoundError:
        print(f"Error: Input file {input_file} not found")
        sys.exit(1)
    except Exception as e:
        print(f"An error occurred: {e}")
        sys.exit(1)

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python process_CGme.py <input_file.csv> <output_file.csv>")
        sys.exit(1)
    
    input_file = sys.argv[1]
    output_file = sys.argv[2]
    
    process_CGme(input_file, output_file)
###end
###process_CGme1.py
import pandas as pd
import sys

def process_cpgme2(input_file, output_file):
    try:
        # Read the CSV file
        df = pd.read_csv(input_file)
        
        # Check if all required columns are present
        required_columns = ['chr', 'start', 'end', 'sample', 'CpGme1']
        for col in required_columns:
            if col not in df.columns:
                raise ValueError(f"Missing required column in input file: {col}")
        
        # Create DataFrames for TPSA and TPS
        tpsa_df = df[df['sample'] == 'TPSA']#TPSD
        tps_df = df[df['sample'] == 'TPS']
        
        # Rename CpGme1 column to corresponding sample name
        tpsa_df = tpsa_df.rename(columns={'CpGme1': 'TPSA_CpGme1'})#TPSD
        tps_df = tps_df.rename(columns={'CpGme1': 'TPS_CpGme1'})
        
        # Merge the two DataFrames based on chr, start, end
        merged_df = pd.merge(tpsa_df, tps_df, on=['chr', 'start', 'end'], how='inner')
        
        # Calculate CpGme2 = TPSA_CpGme1 - TPS_CpGme1
        merged_df['CpGme2'] = merged_df['TPSA_CpGme1'] - merged_df['TPS_CpGme1']#TPSD
        
        # Select the required columns
        result_df = merged_df[['chr', 'start', 'end', 'CpGme2']]
        
        # Save the result to a new CSV file
        result_df.to_csv(output_file, index=False)
        
        print(f"Processing completed. Results have been saved to {output_file}")
        
    except FileNotFoundError:
        print(f"Error: Input file {input_file} not found")
        sys.exit(1)
    except Exception as e:
        print(f"An error occurred: {e}")
        sys.exit(1)

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python process_CGme1.py <input_file.csv> <output_file.csv>")
        sys.exit(1)
    
    input_file = sys.argv[1]
    output_file = sys.argv[2]
    
    process_CGme1(input_file, output_file)
###end
###merge_tops.py 
import pandas as pd
import sys

def process_and_merge(file_a, file_b, base_output_file):
    try:
        # Read both CSV files
        df_a = pd.read_csv(file_a)
        df_b = pd.read_csv(file_b)
        
        # Check if all required columns are present
        required_columns = ['chr', 'start', 'end', 'CpGme2']
        for col in required_columns:
            if col not in df_a.columns or col not in df_b.columns:
                raise ValueError(f"Missing required column in input files: {col}")
        
        # Calculate absolute values for sorting
        df_a['abs_CpGme2'] = df_a['CpGme2'].abs()
        df_b['abs_CpGme2'] = df_b['CpGme2'].abs()
        
        # Sort by absolute values in descending order
        df_a_sorted = df_a.sort_values('abs_CpGme2', ascending=False)
        df_b_sorted = df_b.sort_values('abs_CpGme2', ascending=False)
        
        # Define the percentages to output
        percentages = [10, 5, 1]
        
        # Generate an output file for each percentage
        for pct in percentages:
            # Calculate the number of rows for current percentage
            top_a = df_a_sorted.head(int(len(df_a_sorted) * pct / 100))
            top_b = df_b_sorted.head(int(len(df_b_sorted) * pct / 100))
            
            # Add source identifier
            top_a['PC1'] = 'A'
            top_b['PC1'] = 'B'
            
            # Merge data
            merged_df = pd.concat([top_a, top_b], ignore_index=True)
            
            # Select required columns
            result_df = merged_df[['chr', 'start', 'end', 'CpGme2', 'PC1']]
            
            # Generate output filename with percentage
            output_file = f"{base_output_file}_top{pct}%.txt"
            
            # Save result as txt file, separated by tabs
            result_df.to_csv(output_file, sep='\t', na_rep='nan', index=False)
            
            print(f"TOP{pct}% processing completed, results saved to {output_file}")
            print(f"Total rows in file A: {len(df_a)}, selected TOP{pct}%: {len(top_a)}")
            print(f"Total rows in file B: {len(df_b)}, selected TOP{pct}%: {len(top_b)}")
            print(f"Total rows after merging: {len(result_df)}\n")
        
    except FileNotFoundError:
        print(f"Error: Input file not found")
        sys.exit(1)
    except Exception as e:
        print(f"An error occurred: {e}")
        sys.exit(1)

if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("Usage: python merge_tops.py <A.csv> <B.csv> <output_file_prefix>")
        print("Example: python merge_tops.py dataA.csv dataB.csv result will generate result_top10%.txt, result_top5%.txt, and result_top1%.txt")
        sys.exit(1)
    
    file_a = sys.argv[1]
    file_b = sys.argv[2]
    base_output = sys.argv[3]
    
    process_and_merge(file_a, file_b, base_output)
###end    




