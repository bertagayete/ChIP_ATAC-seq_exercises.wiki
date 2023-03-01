Welcome to the ChIP-seq and ATAC-seq exercises - wiki!

##  4. EN‐TEx ATAC‐seq data: downstream analyses

We will start by running the following docker container:

```Bash
sudo docker run -v $PWD:$PWD -w $PWD --rm -it dgarrimar/epigenomics_course
```

And moving to the ATAC-seq folder. There, we will create the folders to store the bigBed data files:

```Bash
cd ATAC-seq
mkdir analyses
mkdir data/bigBed.files
```
### 1. Retrieve from a newly generated metadata file ATAC-seq peaks (bigBed narrow, pseudoreplicated peaks, assembly GRCh38) for stomach and sigmoid_colon for the same donor used in the previous sections. 

We will visit the [ENCODE](https://www.encodeproject.org/search/?type=Experiment&replicates.library.biosample.donor.uuid=d370683e-81e7-473f-8475-7716d027849b&status=released&status=submitted&status=in+progress&limit=all) portal and select the data collection from the EN-TEx experiments. We will navigate to the selected donor (ENCDO451RUA) and select all experiments derived from this donor (pressing to view all). 

Then, we will narrow down our search to the desired experiments by using the Experiment Search toolbar on the left: `Assay title: ATAC-Seq & Biosample: stomach and sigmoid colon`. Two results are otained.

After it, we will navigate to the Download toggle button at the top. Instead of Download default files, choose the option Selected files. A file called `"files.txt"` will be downloaded. 

We will only download the metadata file provided by ENCODE. The URL of the metadata file is provided on the first line of the `"files.txt"`.
```Bash
../bin/download.metadata.sh "https://www.encodeproject.org/metadata/?replicates.library.biosample.donor.uuid=d370683e-81e7-473f-8475-7716d027849b&status=released&status=submitted&status=in+progress&biosample_ontology.term_name=sigmoid+colon&biosample_ontology.term_name=stomach&assay_title=ATAC-seq&type=Experiment"
head metadata.tsv  # Exploration of the file
```
We will download the bigBed peak files. First, we will obtain the name of the experiments by selecting the ATAC-seq peaks, bigBed narrow, pseudoreplicated peaks, and GRCh38 assembly rows from the `metadata.tsv`.
```Bash
grep -F ATAC-seq metadata.tsv |\
grep -F "bigBed_narrowPeak" |\
grep -F "pseudoreplicated_peaks" |\
grep -F "GRCh38" |\
awk 'BEGIN{FS=OFS="\t"}{print $1, $11, $23}' |\
sort -k2,2 -k1,1r |\
sort -k2,2 -u > analyses/bigBed.peaks.ids.txt
```
If we want to see the experiments names:
```Bash
less analyses/bigBed.peaks.ids.txt  
```
Using these experiments names, we will download the bigBed peak files from ENCODE:
```Bash
cut -f1 analyses/bigBed.peaks.ids.txt |\
while read filename; do   
  wget -P data/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed"; 
done
```
We should check the integrity of the downloaded files by verifying their MD5 hash:
```Bash
for file_type in bigBed bigWig; do  
 
 #Retrieve original MD5 hash from the metadata
 ../bin/selectRows.sh <(cut -f1 analyses/"$file_type".*.ids.txt) metadata.tsv | cut -f1,46 > data/"$file_type".files/md5sum.txt    
 
 #Compute MD5 hash on the downloaded files
 cat data/"$file_type".files/md5sum.txt |\
 while read filename original_md5sum; do      
    md5sum data/"$file_type".files/"$filename"."$file_type" |\   
    awk -v filename="$filename" -v original_md5sum="$original_md5sum" 'BEGIN{FS=" "; OFS="\t"}{print filename, original_md5sum, $1}'    
 done > tmp   
 mv tmp data/"$file_type".files/md5sum.txt    
 
 # Original and computed MD5 hashes differ?
 awk '$2!=$3' data/"$file_type".files/md5sum.txt  

done
```
### 2. For each tissue, run an intersection analysis using BEDTools: report 1) the number of peaks that intersect promoter regions, 2) the number of peaks that fall outside gene coordinates (whole gene body, not just the promoter regions). 

First, we will obtain a Gencode annotation file with the gene body coordinates of protein-coding genes and another one with the promoters coordinates *(the genomic coordinates will be over where we will compute the intersection analysis to obtain the peaks)*. We will use files generated using assembly GRCh38 and Gencode annotation v24.

Downloading the Gencode v24 annotation file from ENCODE:
```Bash
mkdir annotation
wget -P annotation "https://www.encodeproject.org/files/gencode.v24.primary_assembly.annotation/@@download/gencode.v24.primary_assembly.annotation.gtf.gz"
gunzip annotation/gencode.v24.primary_assembly.annotation.gtf.gz # Uncompress the gtf.gz file
```
Exploring the gtf file:
```Bash
less annotation/gencode.v24.primary_assembly.annotation.gtf
```
Retrive gene body coordinates of protein-coding genes, remove mitochondrial genes and move from a 1-based to a 0-based coordinate system:
```Bash
awk '$3=="gene"' annotation/gencode.v24.primary_assembly.annotation.gtf |\
grep -F "protein_coding" |\
cut -d ";" -f1 |\
awk 'BEGIN{OFS="\t"}{print $1, $4, $5, $10, 0, $7, $10}' |\
sed 's/\"//g' |\
awk 'BEGIN{FS=OFS="\t"}$1!="chrM"{$2=($2-1); print $0}' > annotation/gencode.v24.protein.coding.gene.body.bed
```
Obtain a list of promoters ([-2 kb, +2 Kb] from TSS) of protein coding genes and store this file inside the annotation folder:
```Bash
wget -P annotation https://public-docs.crg.es/rguigo/Data/bborsari/UVIC/epigenomics_course/gencode.v24.protein.coding.non.redundant.TSS.bed
```

The two files have been correctly downloaded/generated?
```Bash
cd annotation/
ls
head gencode.v24.protein.coding.non.redundant.TSS.bed
head gencode.v24.protein.coding.gene.body.bed
```
Convert bigBed files from ATAC-seq to BED files:
```Bash
cd ..
mkdir data/bed.files # Create a new directory to store the data
cut -f1 analyses/bigBed.peaks.ids.txt |\
while read filename; do   
  bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed; 
done
```
Intersection analysis:
```Bash
# Create a folder to save the results
mkdir analyses/peaks.analysis

bedtools intersect -h  
```
**Number of peaks that intersect promoter regions:**
```Bash
cut -f-2 analyses/bigBed.peaks.ids.txt |\
while read filename tissue; do 
  bedtools intersect -a data/bed.files/"$filename".bed -b annotation/gencode.v24.protein.coding.non.redundant.TSS.bed -u > analyses/peaks.analysis/peaks.promoters."$tissue".ATAC.txt; 
done

# Count the number of peaks
wc -l analyses/peaks.analysis/peaks.*
```
| Tissue  | Number of peaks |
| :---:  | :---:  |
| Sigmoid colon  | 47871 |
| Stomach | 44749 |

**Number of peaks that fall outside gene coordinates:**
```Bash
# We have to use the option -v to find the non-intersection regions
cut -f-2 analyses/bigBed.peaks.ids.txt |\
while read filename tissue; do 
  bedtools intersect -a data/bed.files/"$filename".bed -b annotation/gencode.v24.protein.coding.gene.body.bed -v > analyses/peaks.analysis/peaks.outside.gene."$tissue".ATAC.txt; 
done

# Count the number of peaks
wc -l analyses/peaks.analysis/peaks.*
```

| Tissue  | Number of peaks |
| :---:  | :---:  |
| Sigmoid colon  | 37035 |
| Stomach | 34537 |

##  5. Distal regulatory activity
### TASK 1: Create a folder regulatory_elements inside epigenomics_uvic
```Bash
cd ..
mkdir regulatory_elements
cd regulatory_elements/
```

### TASK 2: Retrieve from the metadata file H3K27ac and H3K4me1 peaks (bigBed narrow, pseudoreplicated peaks, assembly GRCh38) for stomach and sigmoid_colon

First, we will create the folders to store the data:
```Bash
mkdir analyses
mkdir analyses/peaks.analysis
mkdir data
mkdir data/bigBed.files
```
We will use the [metadata file](https://github.com/bborsari/epigenomics_uvic/wiki/3.1.-EN%E2%80%90TEx-ChIP%E2%80%90seq-data:-how-to-navigate-the-portal-and-run-the-chipnf-pipeline) already downloaded in class to obtain the experiments names.
```Bash
cp /home/me/epigenomics_uvic/ChIP-seq/metadata.tsv /home/me/epigenomics_uvic/regulatory_elements`
```

Experiment names of the bigBed files for H3K27ac:
```Bash
grep -F H3K27ac metadata.tsv |\
grep -F "bigBed_narrowPeak" |\
grep -F "pseudoreplicated_peaks" |\
grep -F "GRCh38" |\
awk 'BEGIN{FS=OFS="\t"}{print $1, $11, $23}' |\
sort -k2,2 -k1,1r |\
sort -k2,2 -u > analyses/bigBed.peaks.ids.txt
```

Experiment names of the bigBed files for H3K4me1:
```Bash
grep -F H3K4me1 metadata.tsv |\
grep -F "bigBed_narrowPeak" |\
grep -F "pseudoreplicated_peaks" |\
grep -F "GRCh38" |\
awk 'BEGIN{FS=OFS="\t"}{print $1, $11, $23}' |\
sort -k2,2 -k1,1r |\
sort -k2,2 -u >> analyses/bigBed.peaks.ids.txt
```
Which are the experiments names?
```Bash
cat analyses/bigBed.peaks.ids.txt`
```

| Experiment names  | Tissue | Histone modification |
| :---:  | :---:  | :---:  |
| ENCFF872UHN  | sigmoid_colon | H3K27ac-human |
| ENCFF977LBD  | stomach | H3K27ac-human |
| ENCFF724ZOF  | sigmoid_colon | H3K4me1-human |
| ENCFF844XRN  | stomach | H3K4me1-human |

Downloading bigBed files from ENCODE usign the experiment names:
```Bash
cut -f1 analyses/bigBed.peaks.ids.txt |\
while read filename; do   
  wget -P data/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed"; 
done
```
Check the integrity of the downloaded files by verifying their MD5 hash:
```Bash
for file_type in bigBed; do   
  ../bin/selectRows.sh <(cut -f1 analyses/"$file_type".*.ids.txt) metadata.tsv | cut -f1,46 > data/"$file_type".files/md5sum.txt    
  cat data/"$file_type".files/md5sum.txt|\
  while read filename original_md5sum; do      
     md5sum data/"$file_type".files/"$filename"."$file_type" |\
     awk -v filename="$filename" -v original_md5sum="$original_md5sum" 'BEGIN{FS=" "; OFS="\t"}{print filename, original_md5sum, $1}'   
  done > tmp    
  mv tmp data/"$file_type".files/md5sum.txt    
  awk '$2!=$3' data/"$file_type".files/md5sum.txt  
done
```
Convert bigBed files of H3K27ac and H3K4me1 peaks to BED files with the bigBedToBed command:
```Bash
mkdir data/bed.files
cut -f1 analyses/bigBed.peaks.ids.txt |\
while read filename; do 
   bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed; 
done
```
We will use the obtained set of ATAC-seq peaks (in section 4) that lie outside gene coordinates in stomach and sigmoid_colon as starting point to build a catalogue of distal regulatory regions.

```Bash
# Copy the bed files with the peaks of each tissue from ATAC-seq folder.
cp /home/me/epigenomics_uvic/ATAC-seq/analyses/peaks.analysis/peaks.outside.gene.sigmoid_colon.ATAC.txt /home/me/epigenomics_uvic/regulatory_elements/analyses/peaks.analysis/
cp /home/me/epigenomics_uvic/ATAC-seq/analyses/peaks.analysis/peaks.outside.gene.stomach.ATAC.txt /home/me/epigenomics_uvic/regulatory_elements/analyses/peaks.analysis/
```
**From the starting catalogue of open regions in each tissue, select those that overlap peaks of H3K27ac AND H3K4me1 in the corresponding tissue.**

**Sigmoid colon**

Intersection of H3K27ac AND H3K4me1 in sigmoid_colon:
```Bash
bedtools intersect -a data/bed.files/ENCFF872UHN.bed -b data/bed.files/ENCFF724ZOF.bed -u > analyses/peaks.analysis/sigmoid_colon.H3K27ac.H3K4me1.txt
```
Intersection of H3K27ac AND H3K4me1 AND ATAC-seq peaks that lie outside gene coordinates in sigmoid_colon:
```Bash
bedtools intersect -a analyses/peaks.analysis/sigmoid_colon.H3K27ac.H3K4me1.txt -b analyses/peaks.analysis/peaks.outside.gene.sigmoid_colon.ATAC.txt -u > analyses/peaks.analysis/sigmoid_colon.distal.regulatory.txt
```

**Stomach**

Intersection of H3K27ac AND H3K4me1 in stomach:
```Bash
bedtools intersect -a data/bed.files/ENCFF977LBD.bed -b data/bed.files/ENCFF844XRN.bed -u > analyses/peaks.analysis/stomach.H3K27ac.H3K4me1.txt
```

Intersection of H3K27ac AND H3K4me1 AND ATAC-seq peaks that lie outside gene coordinates in stomach:
```Bash
bedtools intersect -a analyses/peaks.analysis/stomach.H3K27ac.H3K4me1.txt -b analyses/peaks.analysis/peaks.outside.gene.stomach.ATAC.txt -u > analyses/peaks.analysis/stomach.distal.regulatory.txt
```

Explore the obtained bed files:
```Bash
head analyses/peaks.analysis/stomach.distal.regulatory.txt
head analyses/peaks.analysis/sigmoid_colon.distal.regulatory.txt
```
How many distal regulatory elements candidates have been obtained?
```Bash
wc -l analyses/peaks.analysis/s*
```

| Tissue  | Number of distal candidates |
| :---:  | :---:  |
| Sigmoid colon  | 7994 |
| Stomach | 5329 |

### TASK 3: Retrive regulatory elements located on chr 1 and generate a file regulatory.elements.starts.tsv that contains the name of the regulatory region and the start (5') coordinate of the region.

```Bash
# Create a new folder
mkdir analyses/start.position

# Retrieve columns 2 and 4, corresponding to the 5' coordinate and the name of the original ATAC-seq peak
# Sigmoid colon
awk 'BEGIN{FS=OFS="\t"}$1=="chr1"{print $4,$2}' analyses/peaks.analysis/sigmoid_colon.distal.regulatory.txt > analyses/start.position/sigmoid_colon.regulatory.elements.starts.tsv

head analyses/start.position/sigmoid_colon.regulatory.elements.starts.tsv

# Stomach
awk 'BEGIN{FS=OFS="\t"}$1=="chr1"{print $4,$2}' analyses/peaks.analysis/stomach.distal.regulatory.txt > analyses/start.position/stomach.regulatory.elements.starts.tsv

head analyses/start.position/stomach.regulatory.elements.starts.tsv 
```

### TASK 4: Focus on protein-coding genes located on chromosome 1. From the BED file of gene body coordinates, prepare a tab-separated file called gene.starts.tsv which will store the name of the gene in the first column, and the start coordinate of the gene on the second column.

We will copy the bed file of gene body coordinates from ATAC-seq folder:
```Bash
cp /home/me/epigenomics_uvic/ATAC-seq/annotation/gencode.v24.protein.coding.gene.body.bed /home/me/epigenomics_uvic/regulatory_elements/annotation/
```

And retrieve the wanted columns:
```Bash
awk 'BEGIN{FS=OFS="\t"}{if ($6=="+"){start=$2} else {start=$3}; print $4, start}' annotation/gencode.v24.protein.coding.gene.body.bed > analyses/start.position/gene.starts.tsv

head analyses/start.position/analyses/start.position/gene.starts.tsv
```

### TASK 5: Download the python script inside the epigenomics_uvic/bin folder

```Bash
wget -P ../bin/ https://public-docs.crg.es/rguigo/Data/bborsari/UVIC/epigenomics_course/get.distance.py`
```
Check that the script has been correctly downloaded:
```Bash
python ../bin/get.distance.py -h
```

Edit the python script so that for a given coordinate --start the script returns the closest gene, the start of the gene and the distance of the regulatory element.
```Bash
nano ../bin/get.distance.py
```

Check that the script works fine:
```Bash
python ../bin/get.distance.py --input analyses/start.position/gene.starts.tsv --start 980000
```

### TASK 6: For each regulatory element contained in the file regulatory.elements.starts.tsv, retrieve the closest gene and the distance to the closest gene using the python script you created above. 

```Bash
# Stomach
cat analyses/start.position/stomach.regulatory.elements.starts.tsv |\
while read element start; do     
  python ../bin/get.distance.py --input analyses/start.position/gene.starts.tsv --start "$start"; 
done > analyses/start.position/stomach.regulatoryElements.genes.distances.tsv

head analyses/start.position/stomach.regulatoryElements.genes.distances.tsv

# Sigmoid_colon
cat analyses/start.position/sigmoid_colon.regulatory.elements.starts.tsv |\
while read element start; do     
  python ../bin/get.distance.py --input analyses/start.position/gene.starts.tsv --start "$start"; 
done > analyses/start.position/sigmoid_colon.regulatoryElements.genes.distances.tsv

head analyses/start.position/sigmoid_colon.regulatoryElements.genes.distances.tsv
````

### TASK 7: Use R to compute the mean and the median of the distances stored in regulatoryElements.genes.distances.tsv.

Move to start.postition folder:
```Bash
cd analyses/
cd start.position/
R  # open R in the terminal
```
**Stomach**:
```R
# Open the file
d.stomach<-read.delim("/home/me/epigenomics_uvic/regulatory_elements/analyses/start.position/stomach.regulatoryElements.genes.distances.tsv", header = FALSE)

head(d.stomach)

# Change column names
colnames(d.stomach)<-c("gene","start","dist")

mean(d.stomach$dist)
# 16088.89

median(d.stomach$dist)
# 5346
```
**Sigmoid colon**:
```R
# Open the file
d.colon<-read.delim("/home/me/epigenomics_uvic/regulatory_elements/analyses/start.position/sigmoid_colon.regulatoryElements.genes.distances.tsv", header = FALSE)

head(d.colon)
colnames(d.colon)<-c("gene","start","dist")

mean(d.colon$dist)
# 19689.94

median(d.colon$dist)
# 6369
```
