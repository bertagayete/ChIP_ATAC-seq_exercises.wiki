Welcome to the ChIP-seq and ATAC-seq exercises - wiki!

##  4. EN‐TEx ATAC‐seq data: downstream analyses

We will start by running the following docker container:

```sudo docker run -v $PWD:$PWD -w $PWD --rm -it dgarrimar/epigenomics_course```

And moving to the ATAC-seq folder. There we will create folders to store bigBed data files:

```Bash
cd ATAC-seq
mkdir analyses
mkdir data/bigBed.files
```
#### 1. Retrieve from a newly generated metadata file ATAC-seq peaks (bigBed narrow, pseudoreplicated peaks, assembly GRCh38) for stomach and sigmoid_colon for the same donor used in the previous sections. 

We will visit the ENCODE portal and select the data collection from the EN-TEx experiments. We will navigate to the selected donor (ENCDO451RUA) and select all experiments derived from this donor (pressing to view all). 

Then, we will narrow down our search to the desired experiments by using the Experiment Search toolbar on the left: Assay title: ATAC-Seq & Biosample: stomach and sigmoid colon. Two results are otained.

After it, we will navigate to the Download toggle button at the top. Instead of Download default files, choose the option Selected files. A file called `"files.txt"` will be downloaded. 

We will only download the metadata file provided by ENCODE. The URL of the metadata file is provided on the first line of the `"files.txt"`.
```Bash
../bin/download.metadata.sh "https://www.encodeproject.org/metadata/?replicates.library.biosample.donor.uuid=d370683e-81e7-473f-8475-7716d027849b&status=released&status=submitted&status=in+progress&biosample_ontology.term_name=sigmoid+colon&biosample_ontology.term_name=stomach&assay_title=ATAC-seq&type=Experiment"
head metadata.tsv  #Exploration of the file
```
We will download bigBed peak files. First, we will obtain the name of the experiments by selecting the ATAC-seq peaks, bigBed narrow, pseudoreplicated peaks and GRCh38 assembly rows from the metadata.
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
Using these experiments names, we will download the bigBed peak files from ENCODE
```Bash
cut -f1 analyses/bigBed.peaks.ids.txt |\
while read filename; do   
  wget -P data/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed"; 
done
```
We should check the integrity of the downloaded files by verifying their MD5 hash:
```Bash
for file_type in bigBed bigWig; do   
 ../bin/selectRows.sh <(cut -f1 analyses/"$file_type".*.ids.txt) metadata.tsv | cut -f1,46 > data/"$file_type".files/md5sum.txt;    
 cat data/"$file_type".files/md5sum.txt |\
 while read filename original_md5sum; do      
    md5sum data/"$file_type".files/"$filename"."$file_type" |\   
    awk -v filename="$filename" -v original_md5sum="$original_md5sum" 'BEGIN{FS=" "; OFS="\t"}{print filename, original_md5sum, $1}' ;   
 done > tmp  ;  
 mv tmp data/"$file_type".files/md5sum.txt;    
 awk '$2!=$3' data/"$file_type".files/md5sum.txt;  
done
```
