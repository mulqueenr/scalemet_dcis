# Processing notes from Novaseq lane run of all libraries

Transfer data from seadragon to sbio
```bash
cd /data/rmulqueen/projects/subclonal_wgd/data/260921_novaseq/seq_data #working directory for project
sftp seadragon
get -R /rsrch9/home/genetics/vanloolab/data/methy_wgd/

#data located here:
/data/rmulqueen/projects/subclonal_wgd/data/260921_novaseq/seq_data/methy_wgd/
```

- using custom python script to make demultiplexing barcodes
- using nf-core to demultiplex
- using scalebio pipeline for methylation analysis


All processed plates
| Plate| Chemistry |Index i5 |Index I7|
|---|---|---|---|
|Plate1|Scalebio Chemistry|Scale Bio Plate 1|Scale Bio Plate 1|
|Plate2|Scalebio Chemistry|Scale Bio Plate 2|Scale Bio Plate 2|
|Plate3|Homebrew|Homebrew 1|Homebrew A|
|Plate4|Homebrew|Homebrew 2|Homebrew B|
|Plate5|Homebrew|NOT RUN|NOT RUN|
|Plate6|Homebrew|NOT RUN|NOT RUN|
|Plate11|Homebrew|Homebrew 1|Homebrew B|
|Plate12|Homebrew|Homebrew 2|Homebrew A|
|Plate13|Homebrew|Homebrew 3|Homebrew B|
|Plate14|Homebrew|Homebrew 3|Homebrew C|
|Plate15|Homebrew|NOT RUN|NOT RUN|
|Plate16|Homebrew|NOT RUN|NOT RUN|

Plates 5,6 15 and 16 stored in case we need more methylomes.


Setting up environment variables on SBIO server for project. 
Using scalebio_dcis project folder for already installed tools.

```bash
#export environment variables for working/scratch directories
export SCRATCH="/data/rmulqueen/projects/subclonal_wgd/scratch/scalemet_work"
export TMPDIR="/data/rmulqueen/projects/subclonal_wgd/scratch"
export NXF_SINGULARITY_CACHEDIR="/data/rmulqueen/projects/subclonal_wgd/singularity"
export SINGULARITY_BINDPATH="/data/rmulqueen/projects/scalebio_dcis/tools/ScaleMethyl/bin" #using preinstalled ScaleMethyl pipeline here from scale git repo https://github.com/ScaleBio/ScaleMethyl

#set up directories and variables
projDir="/data/rmulqueen/projects/subclonal_wgd"
scalebio_nf="/data/rmulqueen/projects/scalebio_dcis/tools/ScaleMethyl" #using preinstalled ScaleMethyl pipeline here from scale git repo
params="/data/rmulqueen/projects/scalebio_dcis/tools/scalemet_dcis/src/dcis_runParams.yml"
runDir="${projDir}/data/260921_novaseq"

bclDir="/data/rmulqueen/projects/subclonal_wgd/data/260921_novaseq/seq_data/methy_wgd" #contains all plates run on single lane of novaseq
```

SAMPLE SPECIFIC TN5 SHEETS
Make a sheet per plate processed so it can be run lane-specific on future novaseq runs.

|Processing ID |Sample	ID|	Alternative ID|
|---|---|---|
|1|GEM2.1_LR_1|2A6|
|2|GEM2.1_LR_2|2A7|
|3|GEM2.8_PT_2|2B8|
|4|GEM2.8_PT_3|2B9|
|5|GEM2.12_PT_1|2D6|
|6|GEM2.12_PT_2|2D7|

Samples 1+2 were combined (due to low cell counts)
Will be referred to as GEM2.1_LR_1-2.

*All samples were FACS sorted into D (diploid) and A (aneuloid/WGD gates, and were tagmented with that a priori knowledge)*

Generating a csv of tagmentation wells following scalebio input requirements. Samples loaded by column.
Name should only contain [a-z],[A-Z],[0-9], dash (-)
[GEM2]-[.##]-[LR|PT]-[##]-[A|D]

```bash
mkdir -p ${runDir}
mkdir -p ${runDir}/samplesheets

samples="${runDir}/samplesheets/samples.csv"

echo """sample,barcodes,libName
GEM2-1-LR-12-A,1A07;1B07;1C07;1D07;1E07;1F07;1G07;1H07;1A12;1B12;1C12;1D12;1E12;1F12;1G12;1H12;2A01;2B01;2C01;2D01;2E01;2F01;2G01;2H01;3F07;3G07;3H07;3A09;3B09;3C09;3D09;3E09;3F09;3G09;3H09,ScaleMethyl
GEM2-1-LR-12-D,1A04;1B04;1C04;1D04;1E04;1F04;1G04;1H04;2A12;2B12;2C12;2D12;2E12;2F12;2G12;2H12,ScaleMethyl
GEM2-8-PT-2-A,1A10;1B10;1C10;1D10;1E10;1F10;1G10;1H10;2A04;2B04;2C04;2D04;2E04;2F04;2G04;2H04;2A06;2B06;2C06;2D06;2E06;2F06;2G06;2H06;3A07;3B07,ScaleMethyl
GEM2-8-PT-2-D,1A06;1B06;1C06;1D06;1E06;1F06;1G06;1H06;2A03;2B03;2C03;2D03;2E03;2F03;2G03;2H03;3A02;3B02;3C02;3D02;3E02;3F02;3G02;3H02;3A06;3B06;3C06;3D06;3E06;3F06;3G06;3H06;3C07;3D07;3E07,ScaleMethyl
GEM2-8-PT-3-A,1A05;1B05;1C05;1D05;1E05;1F05;1G05;1H05;2A08;2B08;2C08;2D08;2E08;2F08;2G08;2H08,ScaleMethyl
GEM2-8-PT-3-D,1A02;1B02;1C02;1D02;1E02;1F02;1G02;1H02;2A07;2B07;2C07;2D07;2E07;2F07;2G07;2H07;3A01;3B01;3C01;3D01;3E01;3F01;3G01;3H01;3A11;3B11;3C11;3D11;3E11;3F11;3G11;3H11,ScaleMethyl
GEM2-12-PT-1-A,1A03;1B03;1C03;1D03;1E03;1F03;1G03;1H03;1A09;1B09;1C09;1D09;1E09;1F09;1G09;1H09;2A05;2B05;2C05;2D05;2E05;2F05;2G05;2H05;3A10;3B10;3C10;3D10;3E10;3F10;3G10;3H10,ScaleMethyl
GEM2-12-PT-1-D,1A11;1B11;1C11;1D11;1E11;1F11;1G11;1H11;2A02;2B02;2C02;2D02;2E02;2F02;2G02;2H02;2A10;2B10;2C10;2D10;2E10;2F10;2G10;2H10;3A05;3B05;3C05;3D05;3E05;3F05;3G05;3H05,ScaleMethyl
GEM2-12-PT-2-A,1A08;1B08;1C08;1D08;1E08;1F08;1G08;1H08;3A03;3B03;3C03;3D03;3E03;3F03;3G03;3H03;3A04;3B04;3C04;3D04;3E04;3F04;3G04;3H04;3A12;3B12;3C12;3D12;3E12;3F12;3G12;3H12,ScaleMethyl
GEM2-12-PT-2-D,1A01;1B01;1C01;1D01;1E01;1F01;1G01;1H01;2A09;2B09;2C09;2D09;2E09;2F09;2G09;2H09;2A11;2B11;2C11;2D11;2E11;2F11;2G11;2H11;3A08;3B08;3C08;3D08;3E08;3F08;3G08;3H08,ScaleMethyl""" > ${samples}

```

Pull git repo with code and homebrew indexes

```bash
mkdir -p ${projDir}/tools/
cd ${projDir}/tools/
git clone https://github.com/mulqueenr/scalemet_dcis.git ${projDir}/tools/scalemet_dcis #clone dcis project repo (has homebrew indexes)

git clone https://github.com/ScaleBio/ScaleMethyl ${projDir}/tools/ScaleMethyl 

```

## For scalebio indexes, use ScaleMethyl bcl_convert_sheet.py

```bash
#example
python ${projDir}/tools/ScaleMethyl/bin/bcl_convert_sheet.py \
${runDir}/samplesheets/samples.csv \
${projDir}/tools/ScaleMethyl/references/lib.json \
${bclDir}/RunInfo.xml \
--splitFastq > ${runDir}/samplesheets/plate1-2_samplesheet.csv
```

## For homebrew indexes, use custom script.


All processed plates
| Plate| Chemistry |Index i5 |Index I7|
|---|---|---|---|
|Plate3|Homebrew|Homebrew 1|Homebrew A|
|Plate4|Homebrew|Homebrew 2|Homebrew B|
|Plate11|Homebrew|Homebrew 1|Homebrew B|
|Plate12|Homebrew|Homebrew 2|Homebrew A|
|Plate13|Homebrew|Homebrew 3|Homebrew B|
|Plate14|Homebrew|Homebrew 3|Homebrew C|



Can be pulled from here:

```bash
#sample sheets for homebrew plates, run one plate at a time and merge

python ${projDir}/tools/scalemet_dcis/src/bcl_convert_sheet_pcr.py \
${runDir}/samplesheets/samples.csv \
${projDir}/tools/scalemet_dcis/ref/homebrew.lib.json \
${bclDir}/RunInfo.xml \
--splitFastq \
--i7Set A \
--i5Set 1 > ${runDir}/samplesheets/plate3_samplesheet.csv


python ${projDir}/tools/scalemet_dcis/src/bcl_convert_sheet_pcr.py \
${runDir}/samplesheets/samples.csv \
${projDir}/tools/scalemet_dcis/ref/homebrew.lib.json \
${bclDir}/RunInfo.xml \
--splitFastq \
--i7Set B \
--i5Set 2 > ${runDir}/samplesheets/plate4_samplesheet.csv

python ${projDir}/tools/scalemet_dcis/src/bcl_convert_sheet_pcr.py \
${runDir}/samplesheets/samples.csv \
${projDir}/tools/scalemet_dcis/ref/homebrew.lib.json \
${bclDir}/RunInfo.xml \
--splitFastq \
--i7Set B \
--i5Set 1 > ${runDir}/samplesheets/plate11_samplesheet.csv

python ${projDir}/tools/scalemet_dcis/src/bcl_convert_sheet_pcr.py \
${runDir}/samplesheets/samples.csv \
${projDir}/tools/scalemet_dcis/ref/homebrew.lib.json \
${bclDir}/RunInfo.xml \
--splitFastq \
--i7Set A \
--i5Set 2 > ${runDir}/samplesheets/plate12_samplesheet.csv

python ${projDir}/tools/scalemet_dcis/src/bcl_convert_sheet_pcr.py \
${runDir}/samplesheets/samples.csv \
${projDir}/tools/scalemet_dcis/ref/homebrew.lib.json \
${bclDir}/RunInfo.xml \
--splitFastq \
--i7Set B \
--i5Set 3 > ${runDir}/samplesheets/plate13_samplesheet.csv


python ${projDir}/tools/scalemet_dcis/src/bcl_convert_sheet_pcr.py \
${runDir}/samplesheets/samples.csv \
${projDir}/tools/scalemet_dcis/ref/homebrew.lib.json \
${bclDir}/RunInfo.xml \
--splitFastq \
--i7Set C \
--i5Set 3 > ${runDir}/samplesheets/plate14_samplesheet.csv


```


Make samplesheet input for nf-core demultiplexing.
Only ran one lane (lane 7).
```bash
cd $runDir

#make nf-core input sheet of all sample sheets
echo """id,samplesheet,lane,flowcell
plate1-2,${runDir}/samplesheets/plate1-2_samplesheet.csv,7,${bclDir}
plate3,${runDir}/samplesheets/plate3_samplesheet.csv,7,${bclDir}
plate4,${runDir}/samplesheets/plate4_samplesheet.csv,7,${bclDir}
plate11,${runDir}/samplesheets/plate11_samplesheet.csv,7,${bclDir}
plate12,${runDir}/samplesheets/plate12_samplesheet.csv,7,${bclDir}
plate13,${runDir}/samplesheets/plate13_samplesheet.csv,7,${bclDir}
plate14,${runDir}/samplesheets/plate14_samplesheet.csv,7,${bclDir}
""" > pipeline_samplesheet.csv 
```

# BCL to FASTQ
Using nf-core demultiplex

```bash
mkdir -p $SCRATCH
cd $runDir

#use nf-core to split out fastqs
export NXF_VER=24.04.2
nextflow run nf-core/demultiplex -r 1.6.0 \
    --input pipeline_samplesheet.csv \
    --outdir fastq \
    --trim_fastq false \
    --skip_tools fastp,fastqc,kraken,multiqc,checkqc,falco,md5sum,samshee \
    -profile singularity \
    -w ${SCRATCH} 
```

###################################
#######UP TO HERE##############
###################################

## Clean up FASTQ Files
Removing undetermined reads, so they aren't included in scalebio processing.

```bash
#clean up undetermined reads for each plate
cd $runDir
parallel -j 100 rm {} ::: $(find . -type f -name "Undetermined*.fastq.gz")
```

# Run SCALEMETHYL Pipeline
Splitting plates by 
- homebrew and scale

Homebrew plates require a custom lib.json structure that points to the i7 and i5 custom PCR indexes.

For homebrew running, need to provide the homebrew indexes for splitting:
Library structure with homebrew indexes:
https://github.com/mulqueenr/scalemet_dcis/blob/main/ref/homebrew.lib.json
https://github.com/mulqueenr/scalemet_dcis/blob/main/ref/homebrew_i5.txt
https://github.com/mulqueenr/scalemet_dcis/blob/main/ref/homebrew_i7.txt
https://github.com/mulqueenr/scalemet_dcis/blob/main/ref/tgmt.txt

Example params:
https://github.com/mulqueenr/scalemet_dcis/blob/main/src/dcis_runParams.yml

```bash
mkdir -p ${SCRATCH}
mkdir -p ${runDir}/scalemethyl_pipeline_out

#note for lane-specified splitting fastqdir is one deeper (have to specify lane)
cd ${runDir}
for plate in plate3 plate4 plate11 plate12 plate13 plate14;
do mkdir -p ${runDir}/scalemethyl_pipeline_out/$plate
nice nextflow run ${scalebio_nf} \
--fastqDir ${runDir}/fastq/$plate/L007 \
--samples ${runDir}/samplesheets/samples.csv \
--outDir ${runDir}/scalemethyl_pipeline_out/$plate \
--libStructure ${projDir}/tools/scalemet_dcis/ref/homebrew.lib.json \
--maxMemory 500.GB \
--maxCpus 200 \
-profile singularity \
-params-file ${params} \
-w ${SCRATCH}/scalemet_milestone_work  
done

```

## Example run of scale standard processed plates 1+2

using the defaults lib structure

```bash
plate="plate1-2"
mkdir -p ${runDir}/scalemethyl_pipeline_out/$plate

nice nextflow run ${scalebio_nf} \
--fastqDir ${runDir}/fastq/$plate/L007 \
--samples ${runDir}/samplesheets/samples.csv \
--outDir ${runDir}/scalemethyl_pipeline_out/$plate \
--maxMemory 500.GB \
--maxCpus 200 \
-profile singularity \
-params-file ${params} \
-w ${SCRATCH}/scalemet_milestone_work;

```

Correct all symlink with actual files so scratch can be cleared.

```bash

#also copy all symlink files from scalebio nextflow by following symlinks (so we don't need work dir maintained)
find ${runDir}/scalemethyl_pipeline_out/ -maxdepth 7 -type l -exec bash -c 'cp -L -R "$(readlink -m "$0")" "$0".dereferenced' {} \; #copy files
find ${runDir}/scalemethyl_pipeline_out/ -maxdepth 7 -name "*.dereferenced" -type f -exec bash -c 'mv $0 $(echo $0 | sed -e 's/".dereferenced"//g' -)' {} \; #move to old file names

```

Make amethyst object
```R

Initialize each sequenced plate in amethyst.

```R
library(amethyst)
library(rhdf5)
library(data.table)
library(ggplot2)
library(patchwork)
library(tibble)
library(tidyr)
library(stringr)

library(plyr); library(dplyr)
library(future)
library(furrr)
library(purrr)
library(cowplot)
library(pheatmap)
library(parallel)
#set up ref
gtf <- rtracklayer::readGFF("/data/rmulqueen/projects/scalebio_dcis/ref/gencode.v43.annotation.gtf.gz") #this is the same annotaitons used by cellranger 
for (i in c("gene_name", "exon_number")) {
    gtf$i <- unlist(lapply(gtf$attributes, extractAttributes, i))}

gtf <- dplyr::mutate(gtf, location = paste0(seqid, "_", start, "_", end))
gtf<-gtf %>% filter(seqid %in% c(paste0("chr",c(1:22,"X")))) #filter to autosomes + X

#read in all sample/csv/sample.passingCellsMapMethylStats.csv files into data frame
#make a dataframe of all h5 files also <sample>\t<h5location>
in_dir="/data/rmulqueen/projects/subclonal_wgd/data/260921_novaseq/scalemethyl_pipeline_out"
system(paste0("mkdir -p ",in_dir,"/","amethyst_plate_obj"))

#updated indexChr for chrlist from https://github.com/lrylaarsdam/amethyst/blob/main/R/index.R
#modified h5 read in to be old format
indexChr <- function(obj,
                     type,
                     chrList = NULL,
                     threads = 1) {

  # get barcodes and paths from amethyst object
    barcodes <- row.names(obj@h5paths)
    paths <- obj@h5paths$path

  if (threads > 1) {
    future::plan(future::multicore, workers = threads)
  }

  if (is.null(chrList)) {
    cat("Notice: If a chrList is not specified, chromosomes with underscores will be removed. This is to avoid indexing unwanted data like alternative contigs.\n")
  }

  output <- list()
  output <- furrr::future_pmap(.l = list(paths, barcodes), .f = function(path, bar) {
    tryCatch({
      unique_id <- paste0(bar)
      h5 <- data.table::data.table(rhdf5::h5read(path, name = paste0(type, "/", bar)))
      h5[, index := 1:.N]
      # for each gene, filter the reads based on corresponding chromosome number and make sure the position is in between the gene's start and end.
      # The minimum row number (index) is the start and the number of rows is the count. This portion of the hdf5 file can now be quickly read in for future gene-specific functions.

      #define chr groups
      if (is.null(chrList)) {
        chrs <- as.list(unique(h5$chr[!grepl("_|EBV|M", h5$chr)]))
      } else {
        chrs <- chrList
      }

      index <- furrr::future_map(chrs,
                                 .f = function(x) {
                                   ind <- h5[chr == x]
                                   ind <- ind[, .(cell_id = unique_id, chr = x, start = min(index), count = .N)]
                                   ind
                                 }, .progress = FALSE)
      index <- do.call(rbind, index) # bind to make one data frame
    }, error = function(e) {
      cat("Error processing data for barcode", bar, ":", conditionMessage(e), "\n")
      return(NULL)
    })
  }, .progress = TRUE) # show a progress bar

  if (threads > 1) {
    future::plan(future::sequential)
    gc()
  }
  output <- do.call(rbind, output)
  output <- split(output, output$chr)
  output
}

correct_h5_cellnames<-function(h5,run_id){
    h5list = h5ls(h5)
    print(paste("Correcting",run_id,"metadata cell names in",basename(h5)))

    for (i in 1:nrow(h5list)){
        tryCatch({if(endsWith(h5list[i,"group"],"/CG")){ #just run on CG
            if( !(paste0(h5list[i,"name"],"+",run_id) %in% h5list$name) && !endsWith(h5list[i,"name"],run_id)){
                celldat<-h5read(h5,paste0("CG/",h5list[i,"name"]))
                h5write(celldat, file=h5, name=paste0("CG/",h5list[i,"name"],"+",run_id))
            }
        }}, error =function(e) { cat("Proceeding past line",i,"for",basename(h5),"\n")} )      
    }
}

read_plate_sample_meta<-function(sample_meta){
    sample_name<-gsub(basename(sample_meta),pattern=".allCells.csv",replace="")
    plate_info=strsplit(gsub(sample_meta,pattern=in_dir,replace=""),"/")[[1]][2]
    plate<-strsplit(plate_info,"_")[[1]][1]

    sample_meta<-read.csv(file=sample_meta,colClasses=c("i7_well"="character","i5_well"="character","tgmt_well"="character"))
    sample_meta<-sample_meta[which(sample_meta$pass=="pass"),]
    sample_meta$plate<-plate
    sample_meta$plate_info<-plate_info
    sample_meta$sample<-sample_name

    sample_meta$h5_path<-unlist(lapply(1:nrow(sample_meta),function(x){
        well=sample_meta[x,]$tgmt_well
        h5_file=list.files(paste(in_dir,plate_info,"samples/methylation_coverage/amethyst",sample_name,sep="/"),
                            pattern=well,
                            full.names=T,
                            include.dirs=T)
        return(h5_file)
        }))
    sample_meta$bam_path<-unlist(lapply(1:nrow(sample_meta),function(x){
        well=sample_meta[x,]$tgmt_well
        sample_name=sample_meta[x,]$sample
        bam_file=list.files(paste(in_dir,plate_info,"alignments/dedup",paste0(sample_name,".",well),sep="/"),pattern="dedup.bam",full.names=T,include.dirs=T)
    }))

    print(paste("Generated amethyst object for plate:",as.character(plate_info), "Sample:", as.character(sample_name)))
    return(sample_meta)
}

prepare_amethyst_obj<-function(sample_plate_meta,cpu_count=200){
    #sample_meta is a list of all samples per plate.

    plate_meta<-do.call("rbind",lapply(sample_plate_meta,read_plate_sample_meta))
    plate_info<-plate_meta$plate_info[1]
    obj <- createObject()

    #metadata MUST have a column called mcg_pct for score calculation
    #metadata MUST have a column called cov to regress coverage mias
    obj@metadata<-plate_meta
    row.names(obj@metadata)<-obj@metadata$cell_id

    obj@metadata$FACS_ploidy<-str_sub(obj@metadata$sample, -1)
    obj@metadata$sample_name<-str_sub(obj@metadata$sample, 1,-3)

    obj@h5paths <- data.frame(row.names = c(rownames(obj@metadata)), paths = obj@metadata$h5_path)

    #correct h5 names
    print(paste("Appended",plate_info,"to names in h5 files."))
    mclapply(unique(obj@h5paths$paths),function(i){correct_h5_cellnames(h5=i,plate_info)},mc.cores=cpu_count)
    h5closeAll()

    #correct cell id names
    print(paste("Corrected",plate_info,"metadata cell names."))
    row.names(obj@h5paths)<-paste0(row.names(obj@h5paths),"+",plate_info)
    row.names(obj@metadata)<-paste0(row.names(obj@metadata),"+",plate_info)

    #add ref
    obj@ref<-gtf

    # index files
    obj@index[["chr_cg"]] <- indexChr(obj, 
                                        type = "CG", 
                                        chrList=factor(paste0("chr",c(1:22,"X","Y"))),
                                        threads = cpu_count)

    #initial window genomeMatrix
    obj@genomeMatrices[["cg_100kb_score"]] <- makeWindows(obj,
                                                      stepsize = 100000, 
                                                      type = "CG", 
                                                      metric = "score", 
                                                      index = "chr_cg", 
                                                      nmin = 2,
                                                      threads = cpu_count) 

    print(paste("Saving amethyst object for :",as.character(plate_info)))
    saveRDS(obj,file=paste0(in_dir,"/amethyst_plate_obj/",plate_info,".amethyst.rds"))
    print(sample_plate_meta)
}

plates<-list.files(in_dir)
plates<-plates[grep(plates,pattern="^plate*")]

#generate list of metadata per sample per plate
plates_meta<-lapply(plates,function(plate) list.files(paste(in_dir,plate,"samples",sep="/"),pattern="*allCells.csv",full.names=T))

#make amethyst object per plate
lapply(plates_meta,prepare_amethyst_obj)

#prepare_amethyst_obj(plates_meta[[3]])#rerun of 12 with corrected indexes
#read in plates and merge, then do some initial plotting

#make merged object
amethyst_files=list.files(path=paste0(in_dir,"/amethyst_plate_obj/"),pattern="*.amethyst.rds",recursive=TRUE,full.names=TRUE)
# Read in all amethyst files
window_name="cg_100kb_score"
dat_list<-mclapply(amethyst_files, function(x) {
    obj<-readRDS(x)
    return(obj)},mc.cores=10)

dat <- combineObject(objList = dat_list, genomeMatrices=window_name)

#save merged amethyst
saveRDS(dat,file=paste0(in_dir,"/amethyst_plate_obj/","all_plates.merged.amethyst.rds"))
#save metadata
write.table(dat@metadata,sep="\t",col.names=T,row.names=T,quote=F,paste0(in_dir,"/amethyst_plate_obj/","all_plates.merged.metadata.tsv"))
```


```R
#make some initial plots
library(ggplot2)
library(patchwork)
library(dplyr)
library(amethyst)
in_dir="/data/rmulqueen/projects/subclonal_wgd/data/260921_novaseq/scalemethyl_pipeline_out"
obj<-readRDS(file=paste0(in_dir,"/amethyst_plate_obj/","all_plates.merged.amethyst.rds"))
dir.create(paste0(in_dir,"/plot"))

#cell count per sample/ploidy
plt1<-ggplot(dat@metadata,aes(x=sample_name,fill=FACS_ploidy))+
geom_bar(stat="count",position = "dodge")+
theme_minimal()+
theme(axis.text.x = element_text(angle = 90, hjust = 1))
ggsave(plt1,file=paste0(in_dir,"/plot/","initial.qc.plots.pdf"))

#reads per cell
plt2<-ggplot(dat@metadata,aes(x=sample,y=log10(unique_reads),color=FACS_ploidy))+
geom_jitter(alpha=0.1,size=0.1)+
geom_boxplot(outlier.shape=NA)+
theme_minimal()+
theme(axis.text.x = element_text(angle = 90, hjust = 1))+ylim(c(0,7)) +
facet_wrap(~sample_name,scale="free_x",nrow=1)

#cg cov per sample/ploidy
plt3<-ggplot(dat@metadata,aes(x=sample,y=log10(cg_cov),color=FACS_ploidy))+
geom_jitter(alpha=0.1,size=0.1)+
geom_boxplot(outlier.shape=NA)+
theme_minimal()+
theme(axis.text.x = element_text(angle = 90, hjust = 1))+ylim(c(0,7)) +
facet_wrap(~sample_name,scale="free_x",nrow=1)

#methylation per sample/ploidy
plt4<-ggplot(dat@metadata,aes(x=sample,y=mcg_pct,color=FACS_ploidy))+
geom_jitter(alpha=0.1,size=0.1)+
geom_boxplot(outlier.shape=NA)+
theme_minimal()+
theme(axis.text.x = element_text(angle = 90, hjust = 1))+ylim(c(0,100))+
facet_wrap(~sample_name,scale="free_x",nrow=1)

ggsave(plt1/plt2/plt3/plt4,file=paste0(in_dir,"/plot/","initial.qc.plots.pdf"),height=20)

#plot per plate for batch effects too
#cell count per sample/ploidy
plt1<-ggplot(dat@metadata,aes(x=plate,fill=FACS_ploidy))+
geom_bar(stat="count",position = "dodge")+
theme_minimal()+
theme(axis.text.x = element_text(angle = 90, hjust = 1))

#reads per cell
plt2<-ggplot(dat@metadata,aes(x=sample,y=log10(unique_reads),color=FACS_ploidy))+
geom_jitter(alpha=0.1,size=0.1)+
geom_boxplot(outlier.shape=NA)+
theme_minimal()+
theme(axis.text.x = element_text(angle = 90, hjust = 1))+ylim(c(0,7)) +
facet_wrap(~plate,scale="free_x",nrow=1)

#cg cov per sample/ploidy
plt3<-ggplot(dat@metadata,aes(x=sample,y=log10(cg_cov),color=FACS_ploidy))+
geom_jitter(alpha=0.1,size=0.1)+
geom_boxplot(outlier.shape=NA)+
theme_minimal()+
theme(axis.text.x = element_text(angle = 90, hjust = 1))+ylim(c(0,7)) +
facet_wrap(~plate,scale="free_x",nrow=1)

#methylation per sample/ploidy
plt4<-ggplot(dat@metadata,aes(x=sample,y=mcg_pct,color=FACS_ploidy))+
geom_jitter(alpha=0.1,size=0.1)+
geom_boxplot(outlier.shape=NA)+
theme_minimal()+
theme(axis.text.x = element_text(angle = 90, hjust = 1))+ylim(c(0,100))+
facet_wrap(~plate,scale="free_x",nrow=1)

ggsave(plt1/plt2/plt3/plt4,file=paste0(in_dir,"/plot/","initial.plate.qc.plots.pdf"),height=20)
#looks like plate1-2 had better yield of cells but the coverage and methylation look the same otherwise
#didnt run any stats just got a look at it
#so in total homebrew added 10713 cells, kit yielded 4847
```

# cluster samples


# PCA that iteratively imputes missing values

```R
library(amethyst)
library(irlba)
library(uwot)

in_dir="/data/rmulqueen/projects/subclonal_wgd/data/260921_novaseq/scalemethyl_pipeline_out"
obj<-readRDS(file=paste0(in_dir,"/amethyst_plate_obj/","all_plates.merged.amethyst.rds"))

#params for clustering
suffix="100kb_cluster"
npc=50
reduction_name="irlba"

prcomp_iterative <- function(x, n=10, n_iter=50, min_gain=0.001, ...) {
  mse <- rep(NA, n_iter)
  na_loc <- is.na(x)
  x[na_loc] = 0  # zero is our first guess

  for (i in 1:n_iter) {
    prev_imp <- x[na_loc]  # what we imputed in the previous round
    # PCA on the imputed matrix
    pr <- prcomp_irlba(x, center = F, scale. = F, n = n, ...)
    # impute missing values with PCA
    new_imp <- (pr$x %*% t(pr$rotation))[na_loc]
    x[na_loc] <- new_imp
    # compare our new imputed values to the ones from the previous round
    mse[i] = mean((prev_imp - new_imp) ^ 2)
    # if the values didn't change a lot, terminate the iteration
    gain <- mse[i] / max(mse, na.rm = T)
    if (gain < min_gain) {
      message(paste(c("\n\nTerminated after ", i, " iterations.")))
      break
    }
  }
  pr$mse_iter <- mse[1:i]
  pr
}


#run clustering object (100kb clustering, as first pass, should use VMRs instead in future)
print("Calculating PCA...")
pca <- t(obj@genomeMatrices[["cg_100kb_score"]]) %>%
    scale(center = T, scale = F) %>%
    prcomp_iterative(n = npc)  # this is number of principle components (npc in args)

pca_dims <- pca$x %>% 
magrittr::set_rownames(colnames(obj@genomeMatrices[["cg_100kb_score"]]))

print("Running UMAP...")
umap_obj <- uwot::umap(X=as.matrix(pca_dims), 
                        metric="cosine", 
                        min_dist=0.05, 
                        n_neighbors=25, 
                        seed=2, 
                        ret_nn=T)

umap_tbl <- umap_obj$embedding %>% as.data.frame() %>% 
    mutate(cell=row.names(umap_obj$embedding)) %>%
    magrittr::set_colnames(c("UMAP1", "UMAP2","cell")) 

obj@metadata$UMAP_1_100kb<-umap_tbl[row.names(obj@metadata),]$UMAP1
obj@metadata$UMAP_2_100kb<-umap_tbl[row.names(obj@metadata),]$UMAP2
obj@reductions[[reduction_name]]<-pca_dims

print("Plotting...")
plt_clus<-obj@metadata %>% 
    ggplot(aes(x = UMAP_1_100kb, y = UMAP_2_100kb, color = sample)) +
    geom_point() +
    coord_fixed()

ggsave(plt_clus,file=paste0(in_dir,"/plot/","umap_100kb.sample.pdf"),width=20,height=20)


```

# transfer to lesky

I transferred the full scalemethyl pipeline output files into /rsrch9/home/genetics/vanloolab/Lesky/share_with_ryan
see https://github.com/ScaleBio/ScaleMethyl/blob/main/docs/outputs.md for detailed outputs

of note:
cytosine coverage per cell was generated in two formats
*h5 files* (cg methylation per cytosine per cell)
these are natively used by amethyst for processing
are in folder <plate>/samples/methylation_coverage/amethyst/<sample>/<sample>.<tagmentation_well>_cov.h5
each h5 file has format:
are in h5 format /<sample>/{CG,CH}/<barcode>.*

*allc files* (cg or ch methylation per cytosine per cell)
methscan and python methylation parses use allc
are in folder <plate>/samples/methylation_coverage/allc/<sample>/{CG|CH}

*bam files* (aligned with bsbolt, )
are in folder <plate>/alignments/dedup/<sample>.<tgmt_well>.dedup.bam
reads were deduplicated by unique index, chr, start sides. duplicated reads were removed.

so each bam file contains multiple cells, split by tagmentation well for each plate.
cell barcodes are listed in field1 of the bam file <i7idx>+<i5idx>+<tagmentation_index>

I collated the *metadata* per cell and made initial amethyst objects:
stored in amethyst_plate_obj/all_plates.merged.metadata.tsv
metadata has information on per cell unique read counts, percent methylation globally, tss enrichment etc.
So if you want to use the amethyst object I made you have to update the h5paths slot to your local copies of the h5 files.

I also made some initial quick plots if you wanna take a peek. I think stuff is as expected after our preliminary sequencing so far. 

# Transfer full scalemethyl pipeline output to lesky
```bash
rsync -avzP /data/rmulqueen/projects/subclonal_wgd/data/260921_novaseq/scalemethyl_pipeline_out rmulqueen@seadragon:/rsrch9/home/genetics/vanloolab/Lesky/share_with_ryan
rsync -avzP /data/rmulqueen/projects/subclonal_wgd/processing_notes/ rmulqueen@seadragon:/rsrch9/home/genetics/vanloolab/Lesky/share_with_ryan

#plate 12 update
rsync -avzP /data/rmulqueen/projects/subclonal_wgd/data/260921_novaseq/scalemethyl_pipeline_out/plate12 rmulqueen@seadragon:/rsrch9/home/genetics/vanloolab/Lesky/share_with_ryan/scalemethyl_pipeline_out/plate12
rsync -avzP /data/rmulqueen/projects/subclonal_wgd/data/260921_novaseq/scalemethyl_pipeline_out/plot rmulqueen@seadragon:/rsrch9/home/genetics/vanloolab/Lesky/share_with_ryan/scalemethyl_pipeline_out/plot
rsync -avzP /data/rmulqueen/projects/subclonal_wgd/data/260921_novaseq/scalemethyl_pipeline_out/amethyst_plate_obj rmulqueen@seadragon:/rsrch9/home/genetics/vanloolab/Lesky/share_with_ryan/scalemethyl_pipeline_out/amethyst_plate_obj

```