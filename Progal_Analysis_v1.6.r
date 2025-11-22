##################################################################
##################################################################
## Processing and exploration of DArTseq data
##################################################################
##################################################################
## In-progress script for preliminary processing and exploration.
##
## Requires *SNP_2.csv or *SNP_1.csv file supplied by DArT and matching sample
## *metadata.csv in a folder specific to the DArT run (within
## the data directory).
##
## Recent updates:
## - added gl.overview function to facilitate recording of
##    filtering results
## - do.filter flag to skip filtering if desired
##################################################################
## Load packages
##################################################################

library(dartRverse)
library(dartR.data)
library(dartR.base)
library(StAMPP)
library(gplots)
library(plotly)
library(hierfstat)
library(poppr)
library(tidyr)
library(SNPRelate)
library(ggdendro)
library(readr)
library(viridis)
library(HardyWeinberg)
library(sp)
library(PopGenReport)
library(poppr)
library(vegan)
library(ggplot2)
library(readxl)
library(pheatmap)
library(dartR)
library(rrBLUP)
library(tidyverse)
library(htmlwidgets)
library(seriation)
library(RColorBrewer)
library(ggrepel)
library(LEA)
library(adegenet)
library(tidyr)
library(ggforce)
library(dplyr)
library(sf)
library(rnaturalearth)
library(rnaturalearthdata)
library(ggspatial)
library(prettymapr)

##################################################################
## Setup
##################################################################
## Specify main parameters
setwd("~/P.galbraithiae_Analyses")
overwrite.dir <- FALSE
do.filter <- FALSE
indir <- "Base_Files"  # SNP data for P.gal
analysis_name <- "Progal_Oct_12_Final"

#############################
## Calculate other parameters
#############################
Progal_SNP <- list.files(indir, "Report_DPro24-10166_SNP_1.csv")
if(length(Progal_SNP) == 0) Progal_SNP <- list.files(indir, "Report_DPro24-10166_SNP_1.csv")
dartfile <- file.path(indir, Progal_SNP)

# Read and fix individual metrics file
Progal_Metrics_raw <- list.files(indir, "ind_metrics.csv")
Progal_Metrics_path <- file.path(indir, Progal_Metrics_raw)
metadata0 <- read.csv(Progal_Metrics_path, stringsAsFactors = FALSE)

# Make IDs unique to handle technical replicates
metadata0$id <- make.unique(as.character(metadata0$id))

# Save cleaned version for reproducibility
Progal_Metrics_clean <- file.path(indir, "ind_metrics_unique.csv")
write.csv(metadata0, Progal_Metrics_clean, row.names = FALSE)

# Update reference to cleaned file
Progal_Metrics <- Progal_Metrics_clean

filtsumfile <- file.path("output", analysis_name, "filtering_summary.csv")
outdir <- file.path("output", analysis_name)
if(!dir.exists("output")) dir.create("output")
if(!dir.exists("temp")) dir.create("temp")
if(dir.exists(outdir)){
  if(overwrite.dir){
    print("Overwriting existing directory")
    system(paste0("rm -r ", outdir))
    dir.create(outdir)
  } else print("Directory already exists")
} else dir.create(outdir)

##################################################################
## Load data
##################################################################
if(do.filter){
  Progal_gl <- gl.read.dart(filename = dartfile,
                            ind.metafile = Progal_Metrics,
                            topskip = NULL)

  table(Progal_gl$other$ind.metrics$service)

  write.table(Progal_gl@ind.names, file.path(indir, "gl_summary.txt"), append = TRUE,
              row.names = FALSE, col.names = FALSE, quote = FALSE)

  metadata <- metadata0[match(Progal_gl@ind.names, metadata0$id),]

  # Sort genlight object to match metadata order
  Progal_gl <- Progal_gl[match(metadata$id, Progal_gl@ind.names),]

  # Add metadata to individual metrics
  Progal_gl$other$ind.metrics <- cbind(Progal_gl$other$ind.metrics, metadata)
  Progal_gl@ind.names <- Progal_gl$other$ind.metrics$id

  # Reassign population labels using Subpop field
  pop(Progal_gl) <- as.factor(Progal_gl$other$ind.metrics$Subpop)

  # Recalculate metrics to reflect new population structure
  Progal_gl@other$loc.metrics <- Progal_gl@other$loc.metrics[1:nLoc(Progal_gl), ]
  Progal_gl <- gl.recalc.metrics(Progal_gl)

  # Diagnostics
  print(nInd(Progal_gl))
  print(dim(metadata))
  print(table(pop(Progal_gl)))



  #########################################
  #Skipped this step - genlight already includes metadata
  ####################################
  ## Add sample metadata to Progal_gl - choose which metadata column to use.
  ##  Note: If you want the populations (or species) to be shown in a certain
  ##  order, it is best to change the levels of this factor before you get to this point.

  # splist=c("magnificata","N_hybrid","S_hybrid","conica")
  #splist=unique(metadata$sp)
  #metadata$pop_fac=factor(metadata$sp,levels=splist)
  #Progal_gl@pop <- factor(metadata$pop_fac)
  #table(Progal_gl@pop,useNA = "always")


  ## Sort before adding sample metadata to Progal_gl
  #Progal_gl=Progal_gl[match(metadata$id,Progal_gl$ind.names),]


  ## add metadata to individual metrics in the genlight
  #Progal_gl$other$ind.metrics=cbind(Progal_gl$other$ind.metrics,metadata)
  #length(unique(Progal_gl$other$ind.metrics$id))

  # ## set individual IDs to ind.names
  #Progal_gl$ind.names=Progal_gl$other$ind.metrics$id
##################################################
###################################################

#save genlight and metadata for later when needed
  saveRDS(Progal_gl,file = file.path("temp",paste0(analysis_name,"_unfiltered.rds.gz")),
          compress = "gzip")
  saveRDS(metadata,file = file.path("temp",paste0(analysis_name,"_unfiltered_metadata.rds")))
} else {
  Progal_gl=readRDS(file = file.path("temp",paste0(analysis_name,"_unfiltered.rds.gz")))
  metadata=readRDS(file = file.path("temp",paste0(analysis_name,"_unfiltered_metadata.rds")))
}

##################################################################
## Filter data
##################################################################
# ## Explore data quality - skip this once you have a feel for the data
# ##  Base frequencies across all sites, plus proportions of snps by type:
# ##  transitions (a<>g or c<>t) and transversions (all other snps)
# gl.report.bases(Progal_gl)
# ##  Missing data: proportion of snps with X missing genotypes
# gl.report.callrate(Progal_gl)
# ##  Missing data: proportion of individuals with X missing genotypes
# gl.report.callrate(Progal_gl,method = "ind")
# ##  Distances between 'tags' - identify oversplitting of loci
# # gl.report.hamming(Progal_gl) # requires too much memory
# gl.report.hamming(Progal_gl[,1:10],rs = 5)
# ##  Average repeatability of each snp
# gl.report.repavg(Progal_gl)
# ##  Secondary snps occur when there are multiple snps in a single tag.
# ##  They will be in linkage disequilibrium, so we will thin the data to
# ##  one snp per tag. Some may still be linked, but not many.
# gl.report.secondaries(Progal_gl)
# ##  Monomorphic sites should be filtered out. DArT will have done this
# ##  before the data are provided to us, but if we subsample it, we
# ##  need to do that again.
# gl.report.monomorphs(Progal_gl)
# ##  Check LD - a few for illustration
# # gl.report.ld(Progal_gl) # takes a while without parallelisation
# # gl.report.ld(Progal_gl[,1:10])
# ##  HWE testing needs a population specification
# # Progal_gl@pop=factor(rep(1,nInd(Progal_gl)))
# # gl.report.hwe(Progal_gl) # produces a large dataframe
# gl.report.hwe(Progal_gl[,1:10])
# ##  Look at distribution of observed heterozygosity, as it can indicate
# ##  paralogous loci or clonal reproduction.
# hist(gl.Ho(Progal_gl))
#


## function to report basic statistics about the genlight as filtering progresses

gl.overview=function(gl,step.text=NA,skip.recalc=FALSE){
  if(!skip.recalc)gl=gl.recalc.metrics(gl)
  df=data.frame("Filtering.step"=NA,"nInd"=NA,"nLoc"=NA,"perc.missing"=NA,"mean.rdepth"=NA)
  if(!is.na(step.text))df$Filtering.step[1]=step.text
  df$nInd[1]=nInd(gl)
  df$nLoc[1]=nLoc(gl)
  df$perc.missing[1]=1-mean(gl$other$loc.metrics$CallRate)
  df$mean.rdepth[1]=mean(gl$other$loc.metrics$rdepth)
  return(df)
}
if(do.filter){
  overview=gl.overview(Progal_gl,"Initial dataset",skip.recalc = T)
  write_csv(overview,file.path(outdir,paste0(analysis_name,".filtering_overview.csv")),
            append=FALSE)

  ## Filter data - using the same object to limit memory usage


  ## Filter loci on reproducibility
  Progal_gl1 <- gl.filter.reproducibility(Progal_gl,threshold = 0.95)

  overview=gl.overview(Progal_gl1,"Reproducibility >0.95",skip.recalc = T)
  overview
  write_csv(overview,file.path(outdir,paste0(analysis_name,".filtering_overview.csv")),
            append=TRUE,quote="needed")

  ## Filter loci on call rate
  Progal_gl1 <- gl.filter.callrate(Progal_gl1,method = "loc",threshold = 0.8)

  overview=gl.overview(Progal_gl1,"Locus call rate >0.8",skip.recalc = T)
  overview
  write_csv(overview,file.path(outdir,paste0(analysis_name,".filtering_overview.csv")),
            append=TRUE,quote="needed")

  ## Filter individuals on call rate
  Progal_gl1 <- gl.filter.callrate(Progal_gl1,method = "ind",threshold = 0.7)
  Progal_gl1 <- gl.filter.monomorphs(Progal_gl1)
  Progal_gl1 <- gl.recalc.metrics(Progal_gl1)


  overview=gl.overview(Progal_gl1,"Individual call rate >0.7",skip.recalc = T)
  overview
  write_csv(overview,file.path(outdir,paste0(analysis_name,".filtering_overview.csv")),
            append=TRUE,quote="needed")

  ## Filter loci on average read depth (per called genotype)
  Progal_gl1 <- gl.filter.rdepth(Progal_gl1,lower=5,upper=100)
  Progal_gl1 <- gl.filter.monomorphs(Progal_gl1)
  Progal_gl1 <- gl.recalc.metrics(Progal_gl1)
  overview=gl.overview(Progal_gl1,"Read depth >5 and <100",skip.recalc = T)
  overview
  write_csv(overview,file.path(outdir,paste0(analysis_name,".filtering_overview.csv")),
            append=TRUE,quote="needed")


  ##  If your species reproduces sexually, it is unlikely that observed
  ##  heterozygosity will be > 0.5 - how unlikely it is will depend on the
  ##  sample size, so choose a threshold based on the distribution of Ho.
  hist(gl.Ho(Progal_gl1))
  if(TRUE){
    Progal_gl1 <- Progal_gl1[,gl.Ho(Progal_gl1)<0.6]
    nLoc(Progal_gl1)
    nInd(Progal_gl1)
  }

  overview=gl.overview(Progal_gl1,"Locus observed heterozygosity <0.6",skip.recalc = T)
  overview
  write_csv(overview,file.path(outdir,paste0(analysis_name,".filtering_overview.csv")),
            append=TRUE,quote="needed")



  ##  It often makes sense to filter out loci with very low minor allele
  ##  frequencies, but bear in mind this biases statistics like heterozygosities
  ##  and analyses based on allele frequency spectra.
  ### To base filter on a count, run the following, the select appropriate threshold
  ##based on the output:

#### Extract MAF values
#maf_values <- Progal_gl1@other$loc.metrics$OneRatioRef
#maf_values <- pmin(maf_values, 1 - maf_values)  # Convert to minor allele frequency

#### Total number of loci
#total_loci <- length(maf_values)

#### Define quantiles
#quantiles <- seq(1, 0, by = -0.05)

#### Build summary table
#maf_summary <- data.frame(
#  Quantile = paste0(quantiles * 100, "%"),
#  Threshold = quantile(maf_values, probs = quantiles),
#  stringsAsFactors = FALSE
#)

#maf_summary <- maf_summary %>%
 # mutate(
    #Retained = sapply(Threshold, function(thresh) sum(maf_values >= thresh)),
    #Percent_Retained = round(Retained / total_loci * 100, 1),
    #Filtered = total_loci - Retained,
    #Percent_Filtered = round(Filtered / total_loci * 100, 1)
#  )

#print(maf_summary)

#recalc metrics to match loci
Progal_gl1@other$loc.metrics <- Progal_gl1@other$loc.metrics[1:nLoc(Progal_gl1), ]
Progal_gl1 <- gl.recalc.metrics(Progal_gl1)

Progal_gl1 <- gl.filter.maf(Progal_gl1,threshold = 0.007782101)

  overview=gl.overview(Progal_gl1,"Minor allele frequency = 0.007782101",skip.recalc = T)
  overview
  write_csv(overview,file.path(outdir,paste0(analysis_name,".filtering_overview.csv")),
            append=TRUE,quote="needed")

  ## Filter out sites not at HWE within populations
  ## Note that this should not be used for clonal or inbreeding species, and
  ## it may not make sense for species-level datasets.
  # # gl.report.hwe(Progal_gl1)


  if(TRUE){
    Progal_gl1=gl.filter.hwe(Progal_gl1,alpha = 0.0001,n.pop.threshold = 2)

    overview=gl.overview(Progal_gl1,"HWE test p >0.0001",skip.recalc = T)
    overview
    write_csv(overview,file.path(outdir,paste0(analysis_name,".filtering_overview.csv")),
              append=TRUE,quote="needed")
  }

  #Alternative to above

  # Perform Hardy-Weinberg equilibrium filtering
  #Progal_gl1 <- gl.filter.hwe(Progal_gl1, alpha = 0.0001, n.pop.threshold = 2, n.min = 5)


  # Generate an overview
  overview <- gl.overview(Progal_gl1, "HWE test p >0.0001", skip.recalc = TRUE)

  # Write the overview to a CSV file
  write_csv(overview, file.path(outdir, paste0(analysis_name, ".filtering_overview.csv")), append = TRUE)

  ##  In most circumstances, you'll want to thin to one snp per tag.
  ##  It will usually make sense to select the one with the highest minor allele frequency
  Progal_gl1 <- gl.filter.secondaries(Progal_gl1,method = "random",v=3)## "best" produced an error

  overview=gl.overview(Progal_gl1,"Remove secondary SNPs (random)",skip.recalc = T)
  overview
  write_csv(overview,file.path(outdir,paste0(analysis_name,".filtering_overview.csv")),
            append=TRUE,quote="needed")

#Hamming

 if (TRUE) {
   cat("[", format(Sys.time(), "%H:%M:%S"), "] Starting Hamming filtering...\n")

   timing <- system.time({
     Progal_gl1 <- gl.filter.hamming(Progal_gl1, threshold = 0.2, rs = 5)
     cat("[", format(Sys.time(), "%H:%M:%S"), "] Still filtering...\n")
   })

   cat("[", format(Sys.time(), "%H:%M:%S"), "] Filtering complete. Proceeding to overview...\n")

   overview <- gl.overview(Progal_gl1, "Remove oversplit loci, Hamming distance <0.2", skip.recalc = TRUE)
   print(overview)

   write_csv(
     overview,
     file.path(outdir, paste0(analysis_name, ".filtering_overview.csv")),
     append = TRUE,
     quote = "needed"
   )

   cat("[", format(Sys.time(), "%H:%M:%S"), "] Overview written. Total filtering time:\n")
   print(timing)
 }


  ### LD pruning
   if(TRUE){
     system.time({
       ld_report=gl.report.ld.map(Progal_gl1)
     })
     system.time({
       Progal_gl1=gl.filter.ld(Progal_gl1,ld_report, threshold = 0.5)
     })

     overview=gl.overview(Progal_gl1,"LD pruning, threshold <0.2",skip.recalc = T)
     overview
     write_csv(overview,file.path(outdir,paste0(analysis_name,".filtering_overview.csv")),
               append=TRUE,quote="needed")
     saveRDS(Progal_gl1,file = file.path("temp",paste0(analysis_name,"_ldfilter.rds.gz")),
             compress = "gzip")


     Progal_gl1=readRDS(file = file.path("temp",paste0(analysis_name,"_ldfilter.rds.gz")))
   }


  ## Remove any individuals without a known population ID
  Progal_gl1=Progal_gl1[!is.na(pop(Progal_gl1))]

  ## Recalculate all of the metrics for your filtered genlight
  Progal_gl1 <- gl.recalc.metrics(Progal_gl1)

  ## It's often useful to save the population IDs as a vector
  pop0 <- Progal_gl1@pop
  table(Progal_gl1@pop,useNA = "always")

  ## Sort by individual ID
  Progal_gl1=Progal_gl1[order(indNames(Progal_gl1)),]

  ## To save time filtering in the future, save your filtered data as a
  ## compressed R data object.
  saveRDS(Progal_gl1,file = file.path("temp",paste0(analysis_name,"_filtered.rds.gz")),
          compress = "gzip")

  Progal_gl1=readRDS(file = file.path("temp",paste0(analysis_name,"_filtered.rds.gz")))

######################################
###### More stringent filtering#######
######################################
  #Report to check how much filtering on call rate of individuals and loci will reduce dataset
  gl.report.callrate(
    Progal_gl1,
    method = "loc",
    ind.to.list = 20,
    plot.display = TRUE,
    plot.theme = theme_dartR(),
    plot.colors = NULL,
    plot.dir = NULL,
    plot.file = NULL,
    bins = 50,
    verbose = NULL,
  )

  #now filter

  Progal_gl2  <- gl.filter.callrate(Progal_gl1,method = "loc",threshold = 0.95)
  overview=gl.overview(Progal_gl2,"Locus call rate >0.95",skip.recalc = T)
  overview
  write_csv(overview,file.path(outdir,paste0(analysis_name,".filtering_overview.csv")),
            append=TRUE,quote="needed")

  Progal_gl2  <- gl.filter.callrate(Progal_gl2,method = "ind",threshold = 0.9)
  Progal_gl2=gl.recalc.metrics(Progal_gl2)
  overview=gl.overview(Progal_gl2,"Individual call rate >0.9",skip.recalc = T)
  overview
  write_csv(overview,file.path(outdir,paste0(analysis_name,".filtering_overview.csv")),
            append=TRUE,quote="needed")
###################################################################################
## DartR citation tracking to record citation of packages used in filtering steps ##
###################################################################################

# Check which functions have been used
used_functions <- gl.cite.check()

# Extract citations for those functions
citations <- gl.cite(used_functions)

# Format as a data frame
citation_df <- data.frame(
  Function = names(citations),
  Citation = unlist(citations),
  stringsAsFactors = FALSE
)

# Write to CSV
write_csv(citation_df, file.path(outdir, paste0(analysis_name, "_filtering_citations.csv")))

###############################################################################################

  ## Which samples have been excluded?
  Progal_gl1@ind.names[is.na(match(Progal_gl1@ind.names,Progal_gl2@ind.names))]


  saveRDS(Progal_gl2,file = file.path("temp",paste0(analysis_name,"_filtered2.rds.gz")),
          compress = "gzip")
}else {
  Progal_gl1=readRDS(file.path("temp",paste0(analysis_name,"_filtered.rds.gz")))
  Progal_gl2=readRDS(file.path("temp",paste0(analysis_name,"_filtered2.rds.gz")))

}

## Reduce metadata to match filtered dataset
metadata1 <- metadata[match(Progal_gl1@ind.names,metadata$id),]
metadata2 <- metadata[match(Progal_gl2@ind.names,metadata1$id),]

## Check metadata
Progal_gl1$other$ind.metrics$id[!Progal_gl1$other$ind.metrics$id %in% metadata1$id]
Progal_gl1$other$ind.metrics$id[!Progal_gl1$other$ind.metrics$id %in% metadata1$id]

metadata1$id[!metadata1$id %in% Progal_gl1$other$ind.metrics$id]
metadata1$id[!metadata1$id %in% Progal_gl1$other$ind.metrics$id]

Progal_gl1$ind.names[!Progal_gl1$ind.names %in% Progal_gl1$other$ind.metrics$id]
Progal_gl1$other$ind.metrics$id[!Progal_gl1$other$ind.metrics$id %in% metadata1$id]

# ## identify replicated samples

############Skipped for now###############

 ## Note this may need to be adjusted for different datasets
 metadata1$replicates=c("unique","replicated")[metadata1$id %in% sort(unique(metadata1$id))[which(table(metadata1$id)>1)]+1]
 table(metadata1$replicates)
 metadata1[metadata1$replicates=="replicated",]
 Progal_gl1$other$ind.metrics$replicates=metadata1$replicates
 paired_ids=unique(metadata1$id[metadata1$replicates=="replicated"])
 replist=lapply(as.list(paired_ids),function(a)metadata1$id[metadata1$id==a])
 replist
 repgl <- gl.keep.ind(Progal_gl1, ind.list = unlist(replist), recalc = TRUE)


 ## identify replicated samples
 metadata2$replicates=c("unique","replicated")[metadata2$id %in% sort(unique(metadata2$id))[which(table(metadata2$id)>1)]+1]
 table(metadata2$replicates)
 metadata2[metadata2$replicates=="replicated",]
 Progal_gl2$other$ind.metrics$replicates=metadata2$replicates
 paired_ids=unique(metadata2$id[metadata2$replicates=="replicated"])
 replist2=lapply(as.list(paired_ids),function(a)metadata2$id[metadata2$id==a])
 replist2

##################################################################
## Exploratory ordination
##################################################################
## Load filtered genlight. This is useful to save time when you come back to
##  an analysis - skip if you've just done the filtering.

#readRDS(file = file.path("temp",paste0(analysis_name,"_filtered.rds.gz")))


## Principal coordinates analysis
mypc <- gl.pcoa(Progal_gl2,nfactors = 6)

gl.pcoa.plot(mypc,Progal_gl2,xaxis=1,yaxis=2,interactive=T)
ggsave(file.path(outdir,paste(analysis_name,"pca_1&2.pdf",sep=".")))
gl.pcoa.plot(mypc,Progal_gl2,xaxis=1,yaxis=3,interactive=T)
ggsave(file.path(outdir,paste(analysis_name,"pca_1&3.pdf",sep=".")))
gl.pcoa.plot(mypc,Progal_gl2,xaxis=1,yaxis=4,interactive=T)
ggsave(file.path(outdir,paste(analysis_name,"pca_1&4.pdf",sep=".")))


## Check technical replicates
# gl.pcoa.plot(mypc,Progal_gl2,xaxis=1,yaxis=2,as.pop="replicates",interactive = T)
# gl.pcoa.plot(mypc,Progal_gl2,xaxis=1,yaxis=3,as.pop="replicates",interactive = T)

##################################################################
## Individual-level relationships - identity-by-descent plot
##################################################################
# Save heatmap to PNG
png(file.path(outdir, paste0(analysis_name, "_ibd_heatmap_gl.grm.png")),
    width = 1200, height = 1200, res = 150)
mygrm <- gl.grm(Progal_gl2, plotheatmap = TRUE)
dev.off()

# Save histogram of GRM values
png(file.path(outdir, paste0(analysis_name, "_ibd_histogram_gl.grm.png")),
    width = 1000, height = 800, res = 150)
hist(mygrm, main = "Histogram of GRM values", xlab = "Genomic Relatedness", col = "steelblue")
dev.off()

##################################################################
## Remove technical replicates
##################################################################

Progal_gl1=readRDS(file.path("temp",paste0(analysis_name,"_filtered.rds.gz")))
metadata1 <- metadata[match(Progal_gl1@ind.names,metadata$id),]


## Compare call rate among individuals
ind.callrate <- function(gl){
   cr <- 1-sapply(NA.posi(gl),length)/nLoc(gl)
   ind.cr <- data.frame(cr,pop=gl$pop,ord0=order(cr),ord=NA)[order(gl$pop,cr),]
   ind.cr <- do.call(rbind,lapply(levels(gl$pop),function(a){
     ind.cr$ord[ind.cr$pop==a] <- order(ind.cr$cr[ind.cr$pop==a])
     ind.cr[ind.cr$pop==a,]
   }))
   ind.cr[order(ind.cr$cr),]
 }
 mycr <- ind.callrate(Progal_gl1)


#Identify which member of each pair has a lower call rate
 if(length(replist)>0){
   exclude=ex=as.character(NULL)
   for(i in 1:length(replist)){
     ex=replist[[i]][order(mycr$cr[match(replist[[i]],rownames(mycr))],decreasing = TRUE)][-1]
     exclude=c(exclude,ex)
   }
   exclude
 }

## Also exclude any other samples you want to leave out, e.g. outliers
#exclude=c(exclude,c("PGW1890","RLP184","RLP195a","RLP206a"))

## Remove replicates or ramets with lower call rates
# Progal_gl3=Progal_gl1[which(!indNames(Progal_gl1) %in% exclude),]
# Progal_gl3
# metadata3=metadata1[match(Progal_gl3$ind.names,metadata1$id),]
#
# saveRDS(Progal_gl3,file = file.path("temp",paste0(analysis_name,"_repthinned.rds.gz")),
#         compress = "gzip")

## Thin clones and replicates in more stringently filtered data
## Compare call rate among individuals

# mycr <- ind.callrate(Progal_gl2)
#
# mycr

## Thin replicates in the more stringently filtered dataset
##Identify which member of each pair has a lower call rate
# if(length(replist2)>0){
#   exclude2=ex=as.character(NULL)
#   for(i in 1:length(replist2)){
#     ex=replist2[[i]][order(mycr$cr[match(replist2[[i]],rownames(mycr))],decreasing = TRUE)][-1]
#     exclude2=c(exclude2,ex)
#   }
#   exclude2
# }

## Also exclude any other samples you want to leave out, e.g. outliers
# exclude=c(exclude,c("PGW1890","RLP184","RLP195a","RLP206a"))

# # Remove replicates or ramets with lower call rates
# Progal_gl4=Progal_gl2[which(!indNames(Progal_gl2) %in% exclude2),]
# Progal_gl4
# metadata4=metadata1[match(Progal_gl4$ind.names,metadata1$id),]
#
# saveRDS(Progal_gl4,file = file.path("temp",paste0(analysis_name,"_postfiltering.rds.gz")),
#         compress = "gzip")

##################################################################
## Ordination after thinning of replicates
##################################################################
#read in clonethinned genlight
#Progal_gl2=readRDS(Progal_gl4,file = file.path("temp",paste0(analysis_name,"_clonethinned2.rds.gz")))
## Run PCoA again
# gl.pcoa.plot(
#   mypc4,
#   Progal_gl4,
#   xaxis = 1,
#   yaxis = 2,
#   as.pop = "Shortname",
#   ellipse = TRUE
# )

# ## add in Progal_gl4 without clone-thinning
Progal_gl4 <- Progal_gl2

# Remove some stray technical replicates
# Load required library
library(adegenet)


# Define the IDs of samples you want to remove
samples_to_remove <- c("HP-12-55.1", "HP-25-155.1")  # Replace with actual IDs

# Check which samples exist in the object
existing_samples <- indNames(Progal_gl4)
missing <- setdiff(samples_to_remove, existing_samples)
if (length(missing) > 0) {
  warning(paste("These samples were not found in Progal_gl4:", paste(missing, collapse = ", ")))
}

# Remove the samples
Progal_gl4_filtered <- Progal_gl4[!(indNames(Progal_gl4) %in% samples_to_remove), ]

# Confirm removal
message(paste("Original sample count:", length(existing_samples)))
message(paste("Filtered sample count:", length(indNames(Progal_gl4_filtered))))

Progal_gl4 = Progal_gl4_filtered

# ## Plot scores on first three axes, plotted with and without a legend
####### Principal components analysis
mypc4 <- gl.pcoa(Progal_gl4,nfactors = 6)

# Axes 1&2
gl.pcoa.plot(mypc4,Progal_gl4,xaxis=1,yaxis=2)
ggsave(file.path(outdir,paste0(analysis_name,"_filt_PCoA_1vs2.pdf")))
gl.pcoa.plot(mypc4,Progal_gl4,xaxis=1,yaxis=2,pop.labels="legend")
ggsave(file.path(outdir,paste0(analysis_name,"_filt_PCoA_1vs2_legend.pdf")))

# Axes 1&3
gl.pcoa.plot(mypc4,Progal_gl4,xaxis=1,yaxis=3)
ggsave(file.path(outdir,paste0(analysis_name,"_filt_PCoA_1vs3.pdf")))
gl.pcoa.plot(mypc4,Progal_gl4,xaxis=1,yaxis=3,pop.labels="legend")
ggsave(file.path(outdir,paste0(analysis_name,"_filt_PCoA_1vs3_legend.pdf")))

# Axes 1&4
gl.pcoa.plot(mypc4,Progal_gl4,xaxis=1,yaxis=4)
ggsave(file.path(outdir,paste0(analysis_name,"_filt_PCoA_1vs4.pdf")))
gl.pcoa.plot(mypc4,Progal_gl4,xaxis=1,yaxis=4,pop.labels="legend")
ggsave(file.path(outdir,paste0(analysis_name,"_filt_PCoA_1vs4_legend.pdf")))

# Axes 1&5
gl.pcoa.plot(mypc4,Progal_gl4,xaxis=1,yaxis=5)
ggsave(file.path(outdir,paste0(analysis_name,"_filt_PCoA_1vs5.pdf")))
gl.pcoa.plot(mypc4,Progal_gl4,xaxis=1,yaxis=5,pop.labels="legend")
ggsave(file.path(outdir,paste0(analysis_name,"_filt_PCoA_1vs5_legend.pdf")))

#
# # ## Plot scores on first three axes, plotted with and without a legend
# gl.pcoa.plot(mypc4,Progal_gl4,xaxis=1,yaxis=2,as.pop="sp")
# ggsave(file.path(outdir,paste0(analysis_name,"_filt_PCoA_1vs2.pdf")))
# gl.pcoa.plot(mypc4,Progal_gl4,xaxis=1,yaxis=2,as.pop="sp",pop.labels="legend")
# ggsave(file.path(outdir,paste0(analysis_name,"_filt_PCoA_1vs2_legend.pdf")))

# gl.pcoa.plot(mypc4,Progal_gl4,xaxis=1,yaxis=3,as.pop="sp")
# ggsave(file.path(outdir,paste0(analysis_name,"_filt_PCoA_1vs3.pdf")))
# gl.pcoa.plot(mypc4,Progal_gl4,xaxis=1,yaxis=3,as.pop="sp",pop.labels="legend")
# ggsave(file.path(outdir,paste0(analysis_name,"_filt_PCoA_1vs3_legend.pdf")))


# Define a colourblind-friendly 16-colour palette (Paul Tol)
cb_palette_16 <- c(
  "#332288", "#88CCEE", "#44AA99", "#117733", "#999933", "#DDCC77",
  "#661100", "#CC6677", "#882255", "#AA4499", "#DDDDDD", "#000000",
  "#004488", "#997700", "#AA7700", "#EE7733"
)

############# AXES 1 & 2 ###########
# Generate the interactive PCoA plot
pcoa_all <- gl.pcoa.plot(
  glPca = mypc4,
  x = Progal_gl4,
  xaxis = 1,
  yaxis = 2,
  interactive = TRUE,
  pt.colors = cb_palette_16,
  pop.labels = "legend",  # shows legend instead of labels on points
  pt.size = 2,
  label.size = 1,
  axis.label.size = 1.5
)

# Update the legend title
pcoa_all <- layout(pcoa_all, legend = list(title = list(text = "Subpopulation")))

# Save the interactive plot as HTML
html_pcoa_all <- file.path(outdir, paste0(analysis_name, "PCoA_all_1_vs_2_with_legend.html"))
htmlwidgets::saveWidget(pcoa_all, file = html_pcoa_all, selfcontained = FALSE, libdir = "plotly_libs")

############# AXES 1 & 3 ###########
# Generate the interactive PCoA plot
pcoa_all <- gl.pcoa.plot(
  glPca = mypc4,
  x = Progal_gl4,
  xaxis = 1,
  yaxis = 3,
  interactive = TRUE,
  pt.colors = cb_palette_16,
  pop.labels = "legend",  # shows legend instead of labels on points
  pt.size = 2,
  label.size = 1,
  axis.label.size = 1.5
)

# Update the legend title
pcoa_all <- layout(pcoa_all, legend = list(title = list(text = "Subpopulation")))

# Save the interactive plot as HTML
html_pcoa_all <- file.path(outdir, paste0(analysis_name, "PCoA_all_1_vs_3_with_legend.html"))
htmlwidgets::saveWidget(pcoa_all, file = html_pcoa_all, selfcontained = FALSE, libdir = "plotly_libs")


############# AXES 1 & 4 ###########
# Generate the interactive PCoA plot
pcoa_all <- gl.pcoa.plot(
  glPca = mypc4,
  x = Progal_gl4,
  xaxis = 1,
  yaxis = 4,
  interactive = TRUE,
  pt.colors = cb_palette_16,
  pop.labels = "legend",  # shows legend instead of labels on points
  pt.size = 2,
  label.size = 1,
  axis.label.size = 1.5
)

# Update the legend title
pcoa_all <- layout(pcoa_all, legend = list(title = list(text = "Subpopulation")))

# Save the interactive plot as HTML
html_pcoa_all <- file.path(outdir, paste0(analysis_name, "PCoA_all_1_vs_4_with_legend.html"))
htmlwidgets::saveWidget(pcoa_all, file = html_pcoa_all, selfcontained = FALSE, libdir = "plotly_libs")


############# AXES 1 & 5 ###########
# Generate the interactive PCoA plot
pcoa_all <- gl.pcoa.plot(
  glPca = mypc4,
  x = Progal_gl4,
  xaxis = 1,
  yaxis = 5,
  interactive = TRUE,
  pt.colors = cb_palette_16,
  pop.labels = "legend",  # shows legend instead of labels on points
  pt.size = 2,
  label.size = 1,
  axis.label.size = 1.5
)

# Update the legend title
pcoa_all <- layout(pcoa_all, legend = list(title = list(text = "Subpopulation")))

# Save the interactive plot as HTML
html_pcoa_all <- file.path(outdir, paste0(analysis_name, "PCoA_all_1_vs_5_with_legend.html"))
htmlwidgets::saveWidget(pcoa_all, file = html_pcoa_all, selfcontained = FALSE, libdir = "plotly_libs")

########################## Separate DD and HP Genlights and PCA for exploration ########################
#Convert xy data before creating a Holey Plains only Genlight for later
#for conversion of lat lon to UTM
head(Progal_gl4$other$ind.metrics)
Progal_gl4$other$latlon=Progal_gl4$other$ind.metrics[,c("lat","lon")]
coords <- Progal_gl4$other$ind.metrics[,c("lat","lon")]


LongLatToUTM<-function(x,y,zone){
  xy <- data.frame(ID = 1:length(x), X = x, Y = y)
  coordinates(xy) <- c("X", "Y")
  proj4string(xy) <- CRS("+proj=longlat +datum=WGS84")  ## for example
  res <- spTransform(xy, CRS(paste("+proj=utm +zone=",zone," ellps=WGS84",sep='')))
  return(as.data.frame(res))
}

LongLatToUTM(coords$lon,coords$lat,55)

Progal_gl4$other$xy=LongLatToUTM(coords$lon,coords$lat,55)
nInd(Progal_gl4)
dim(Progal_gl4$other$xy)
Progal_gl4$other$xy=Progal_gl4$other$xy[,-1]
names(Progal_gl4$other$xy)=c("x","y")

mygi=gl2gi(Progal_gl4)


## Show summary and slots
mygi
pop(mygi)
table(pop(mygi))

## Plot sampling locations
ggplot(mygi$other$xy,aes(x,y,col=mygi$pop))+
  geom_point()

table(mygi$other$xy[,1],mygi$pop)

ggplot(mygi$other$xy,aes(x,y,col=mygi$pop))+
  geom_point()+geom_jitter(width=10,height=10)

ggplot(mygi$other$xy,aes(x,y,col=mygi$pop))+
  geom_point()+geom_jitter(width=100,height=100)


#Unique genlights for HP & DD Pops
Progal_HP <- Progal_gl4[grepl("^HP", Progal_gl4@other$ind.metrics$pop), ]
Progal_DD <- Progal_gl4[grepl("^DD", Progal_gl4@other$ind.metrics$pop), ]

#Holey Plains only
mypc5 <- gl.pcoa(Progal_HP,nfactors = 10)

## Interactive plot
pcoa_plot <- gl.pcoa.plot(mypc5,Progal_HP,xaxis=1,yaxis=2,interactive = T)
html_file <- file.path(outdir, paste0(analysis_name, "HP_PCoA_1_vs_2_with_legend.html"))
htmlwidgets::saveWidget(pcoa_plot, file = html_file, selfcontained = FALSE,  libdir = "plotly_libs"
)
layout(pcoa_plot, showlegend = TRUE)

pcoa_plot <- gl.pcoa.plot(mypc5,Progal_HP,xaxis=1,yaxis=3,interactive = T)
html_file <- file.path(outdir, paste0(analysis_name, "HP_PCoA_1_vs_3_with_legend.html"))
htmlwidgets::saveWidget(pcoa_plot, file = html_file, selfcontained = FALSE,  libdir = "plotly_libs"
)
layout(pcoa_plot, showlegend = TRUE)

#Dutson Downs only with interactive plot saved
mypc6 <- gl.pcoa(Progal_DD,nfactors = 10)
pcoa_plot <- gl.pcoa.plot(mypc6,Progal_DD,xaxis=1,yaxis=2,interactive = T)
html_file <- file.path(outdir, paste0(analysis_name, "DD_PCoA_1_vs_2_with_legend.html"))
htmlwidgets::saveWidget(pcoa_plot, file = html_file, selfcontained = FALSE,  libdir = "plotly_libs"
)
layout(pcoa_plot, showlegend = TRUE)


pcoa_plot <- gl.pcoa.plot(mypc6,Progal_DD,xaxis=1,yaxis=3,interactive = T)
html_file <- file.path(outdir, paste0(analysis_name, "DD_PCoA_1_vs_3_with_legend.html"))
htmlwidgets::saveWidget(pcoa_plot, file = html_file, selfcontained = FALSE,  libdir = "plotly_libs"
)
layout(pcoa_plot, showlegend = TRUE)




###################### Grid of combined plots using plotly #########################


# Define the colourblind-friendly palette
cb_palette_16 <- c(
  "#332288", "#88CCEE", "#44AA99", "#117733", "#999933", "#DDCC77",
  "#661100", "#CC6677", "#882255", "#AA4499", "#DDDDDD", "#000000",
  "#004488", "#997700", "#AA7700", "#EE7733"
)

# Get subpopulations and assign colors
subpops <- levels(Progal_gl4@pop)
pt_colors_named <- setNames(cb_palette_16[1:length(subpops)], subpops)

# Optional: override specific subpopulation colors
pt_colors_named["HPSW"] <- "#000000"
pt_colors_named["HPCW"] <- "#EE7733"

# Generate only the first two plots
p1 <- gl.pcoa.plot(mypc4, Progal_gl4, xaxis = 1, yaxis = 2, interactive = TRUE, pt.colors = pt_colors_named, pop.labels = "legend", pt.size = 1.5)
p2 <- gl.pcoa.plot(mypc4, Progal_gl4, xaxis = 1, yaxis = 3, interactive = TRUE, pt.colors = pt_colors_named, pop.labels = "legend", pt.size = 1.5)

# Define the fix_legend function
fix_legend <- function(plot, show = FALSE) {
  for (i in seq_along(plot$x$data)) {
    trace <- plot$x$data[[i]]
    if (is.null(trace$name) || trace$name == "" || grepl("^trace", trace$name)) {
      trace$showlegend <- FALSE
    } else {
      trace$legendgroup <- trace$name
      trace$showlegend <- show && !trace$name %in% shown_names
      if (trace$showlegend) shown_names <<- c(shown_names, trace$name)
    }
    plot$x$data[[i]] <- trace
  }
  return(plot)
}

# Track which subpopulations have already been shown
shown_names <- character(0)

# Apply the legend fix
p1 <- fix_legend(p1, show = TRUE)
p2 <- fix_legend(p2, show = FALSE)



# Combine p1 and p2 stacked vertically
combined_pcoa <- subplot(
  p1, p2,
  nrows = 2,
  margin = 0.04,
  titleX = TRUE,
  titleY = TRUE,
  shareX = FALSE,
  shareY = FALSE,
  widths = c(1),         # single column
  heights = c(0.5, 0.5)  # equal height for each row
)

# Add shared legend title and position it at the bottom
combined_pcoa <- layout(
  combined_pcoa,
  legend = list(
    orientation = "h",
    x = 0.5,
    xanchor = "center",
    y = -0.2,
    title = list(text = "Subpopulation")
  )
)

# Save the combined plot
html_combined <- file.path(outdir, paste0(analysis_name, "_PCoA_combined_axes_1_vs_2_3_stacked.html"))
saveWidget(combined_pcoa, file = html_combined, selfcontained = FALSE, libdir = "plotly_libs")

##################################################################
## Pop summary statistics
#################################################################

############################################################################
# Test if F differs from zero
# with permutation and rarefaction per population. And test pairwise significance
# of differences in Ho between each subpop.
############################################################################

library(poppr)
library(tidyverse)

# Setup
set.seed(123)
n_perm <- 1000
min_n <- min(table(pop(Progal_gl4)))
pops <- levels(pop(Progal_gl4))

# Generate rarefied samples for each population
rarefied_samples <- map(pops, function(pop_name) {
  replicate(n_perm, sample(which(pop(Progal_gl4) == pop_name), min_n), simplify = FALSE)
})
names(rarefied_samples) <- pops

# Get expected heterozygosity (uHe) for all populations
pop_summary <- gl.report.heterozygosity(Progal_gl4)
expected_uHe <- data.frame(
  population = pop_summary$pop,
  uHe        = pop_summary$uHe
)

# Calculate permuted Ho and Fis for each permutation
perm_fis <- map_dfr(pops, function(pop_name) {
  samples <- rarefied_samples[[pop_name]]
  uHe <- expected_uHe$uHe[expected_uHe$population == pop_name]

  tibble(
    population = pop_name,
    permutation_id = seq_along(samples),
    perm_mean_Ho = map_dbl(samples, ~ mean(apply(tab(Progal_gl4[.x, ]), 1, function(x) {
      sum(x == 1, na.rm = TRUE) / sum(!is.na(x))
    }), na.rm = TRUE)),
    uHe = uHe
  ) %>%
    mutate(perm_Fis_value = 1 - (perm_mean_Ho / uHe))
})

# Calculate mean Fis per permutation
perm_fis_means <- perm_fis %>%
  group_by(population, permutation_id) %>%
  summarise(
    mean_Fis = mean(perm_Fis_value),
    mean_Ho = mean(perm_mean_Ho),
    uHe = first(uHe),
    .groups = "drop"
  )

# Test whether zero is outside the 95% CI and calculate p-value
perm_fis_summary <- perm_fis_means %>%
  group_by(population) %>%
  summarise(
    perm_mean_Ho = mean(mean_Ho),
    uHe = first(uHe),
    perm_mean_Fis = mean(mean_Fis),
    lower_CI = quantile(mean_Fis, 0.025),
    upper_CI = quantile(mean_Fis, 0.975),
    p_value = mean(abs(mean_Fis) >= abs(0)),  # proportion of values as extreme as zero
    zero_outside_CI = !(0 >= lower_CI & 0 <= upper_CI),
    significant = ifelse(zero_outside_CI, "Yes", "No"),
    direction = ifelse(perm_mean_Fis < 0, "Negative", "Positive")
  )

# Save results
write_csv(perm_fis_summary, file.path(outdir, paste0(analysis_name, "_Fis_permutation_test_results.csv")))


# Test for significance of differences in calculated Ho between subpops

library(coin)
library(dplyr)
library(readr)
library(tibble)

# Rarefy het_data to equal sample size per population
min_n <- table(het_data$population) %>% min()

rarefied_het_data <- het_data %>%
  group_by(population) %>%
  slice_sample(n = min_n) %>%
  ungroup()

# Global permutation-based ANOVA on rarefied data
perm_anova <- oneway_test(Ho ~ population, data = rarefied_het_data,
                          distribution = approximate(nresample = 1000))

# Format p-value for maximum resolution of result
p_raw <- as.numeric(pvalue(perm_anova))
p_value <- ifelse(p_raw == 0, "<0.00002", as.character(round(p_raw, 5)))
anova_p <- as.numeric(pvalue(perm_anova))

global_summary <- tibble(
  test_type     = "Global Ho difference across populations (rarefied)",
  population_1  = NA,
  population_2  = NA,
  p_value       = anova_p,
  significant   = ifelse(anova_p < 0.05, "Yes", "No")
)

write_csv(global_summary, file.path(outdir, paste0(analysis_name, "_global_Ho_difference_test_rarefied.csv")))

# Define the colourblind-friendly palette
cb_palette_16 <- c(
  "#332288", "#88CCEE", "#44AA99", "#117733", "#999933", "#DDCC77",
  "#661100", "#CC6677", "#882255", "#AA4499", "#DDDDDD", "#000000",
  "#004488", "#997700", "#AA7700", "#EE7733"
)

# Get subpopulations and assign colors
subpops <- levels(Progal_gl4@pop)
pt_colors_named <- setNames(cb_palette_16[1:length(subpops)], subpops)

# Optional: override specific subpopulation colors
pt_colors_named["HPSW"] <- "#000000"
pt_colors_named["HPCW"] <- "#EE7733"

# Violin plot of permuted F values
plot_violin <- ggplot(perm_fis, aes(x = population, y = perm_Fis_value, fill = population)) +
  geom_violin(trim = FALSE, alpha = 0.5) +
  geom_boxplot(width = 0.1, outlier.shape = NA, color = "black") +
  geom_jitter(aes(color = population), width = 0.2, alpha = 0.3, size = 0.5) +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 3, color = "red") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  scale_fill_manual(values = pt_colors_named) +
  scale_color_manual(values = pt_colors_named) +
  labs(
    title = "Distribution of Permuted F Values by Subpopulation",
    x = "Subpopulation",
    y = "Permuted F"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90),
    legend.position = "none"  # Remove legend
  )

# Preview plot
print(plot_violin)

# Save to file
ggsave(file.path(outdir, paste0(analysis_name, "_Fis_permutation_violin_plot.png")),
       plot = plot_violin, width = 8, height = 6)
# Pairwise permutation ANOVAs on rarefied data
set.seed(123)
pairwise_perm <- lapply(pairwise_list, function(pair) {
  sub_data <- rarefied_het_data %>% filter(population %in% pair)
  test <- oneway_test(Ho ~ population, data = sub_data,
                      distribution = approximate(nresample = 1000))
  p_raw <- as.numeric(pvalue(test))

  mean_ho_1 <- mean(sub_data$Ho[sub_data$population == pair[1]], na.rm = TRUE)
  mean_ho_2 <- mean(sub_data$Ho[sub_data$population == pair[2]], na.rm = TRUE)

  tibble(
    test_type     = "Pairwise Ho difference (rarefied)",
    population_1  = pair[1],
    population_2  = pair[2],
    mean_Ho_1     = round(mean_ho_1, 5),
    mean_Ho_2     = round(mean_ho_2, 5),
    p_value       = if(p_raw < 0.00002) {
      "<0.00002"
    } else {
      format(round(p_raw, 5), nsmall = 5)
    },
    significant   = ifelse(p_raw < 0.05, "Yes", "No")
  )
})

pairwise_df <- bind_rows(pairwise_perm)

write_csv(pairwise_df, file.path(outdir, paste0(analysis_name, "_pairwise_Ho_difference_tests_rarefied.csv")))

citation("coin")

########################################################################
## Heterozygosity and F statistics plus confidence intervals with hierfstat
###########################################################################

# Convert genlight to genind and hierfstat objects
mygi <- gl2gi(Progal_gl4)
myhf <- genind2hierfstat(mygi)

# Compute basic stats per population
sumstats <- basic.stats(myhf)

# Build population summary table
pop_summary <- data.frame(
  pop = popNames(mygi),
  N = c(table(pop(mygi))),
  Ho = colMeans(sumstats$Ho, na.rm = TRUE),
  HoSD = sapply(as.data.frame(sumstats$Ho), sd, na.rm = TRUE),
  uHe = colMeans(sumstats$Hs, na.rm = TRUE),
  uHeSD = sapply(as.data.frame(sumstats$Hs), sd, na.rm = TRUE)
)

# Calculate Fwp (inbreeding coefficient)
pop_summary$Fwp <- (pop_summary$uHe - pop_summary$Ho) / pop_summary$uHe

# Bootstrap for Fis confidence intervals
bootfwp <- boot.ppfis(myhf, nboot = 1000, quant = c(0.025, 0.975))
names(bootfwp$fis.ci) <- c("fwp.ll", "fwp.ul")

# Join bootstrap CI to summary
pop_summary <- cbind(pop_summary, bootfwp$fis.ci)

# Save summary table to outdir
summary_file <- file.path(outdir, "WR_patch_inbreeding_summary.csv")
write.csv(pop_summary, summary_file, row.names = FALSE)

# Plot Fwp with confidence intervals
p <- ggplot(pop_summary, aes(x = pop, y = Fwp, ymin = fwp.ll, ymax = fwp.ul)) +
  geom_pointrange(size = 0.2, linewidth = 0.5) +
  geom_hline(aes(yintercept = 0), col = "gray41") +
  theme(axis.text.x = element_text(angle = 90)) +
  scale_y_continuous(breaks = seq(-1, 1, 0.25)) +
  labs(y = expression(italic(F[wp])))

# Save plot to outdir
plot_file <- file.path(outdir, "WR_patch_inbreeding_coefficients.pdf")
ggsave(plot_file, plot = p, width = 8, height = 6)

# Confirm outputs
cat("Files saved to:", outdir, "\n",
    "- Summary table:", summary_file, "\n",
    "- Plot:", plot_file, "\n")

###############################
# boxplot of permuted Ho values
###################################

plot_perm_box <- ggplot(perm_fis_means, aes(x = population, y = mean_Ho)) +
  # Boxplot showing distribution of permuted Ho
  geom_boxplot(outlier.shape = NA, width = 0.5, fill = "grey80", color = "black") +

  # Jittered permuted Ho points
  geom_jitter(aes(color = population),
              width = 0.2, alpha = 0.4, size = 1, shape = 18) +

  # Add uHe as a single point per population
  geom_point(data = expected_uHe,
             aes(x = population, y = uHe),
             color = "red", shape = 17, size = 3) +

  scale_color_manual(values = pt_colors_named) +
  labs(
    title = "Permuted Heterozygosity (Ho) with uHe Reference",
    x = "Subpopulation",
    y = expression(italic(H[o]))
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )

# Preview
print(plot_perm_box)

# Save
ggsave(file.path(outdir, paste0(analysis_name, "_Ho_permutation_boxplot_with_uHe.png")),
       plot = plot_perm_box, width = 8, height = 6)
#########################################################################################
# Bottleneck test - Unreliable - needs further work
#########################################################################################

library(tidyverse)
library(adegenet)
library(pegas)
library(gridExtra)

# Split genind object by population
pop_list <- seppop(mygi)

# Initialize containers
plot_list <- list()
summary_table <- tibble(
  population = character(),
  wilcoxon_W = numeric(),
  p_value = numeric(),
  interpretation = character()
)
all_het_data <- tibble()

# Loop through each population
for (pop_name in names(pop_list)) {

  gi_pop <- pop_list[[pop_name]]

  # Extract locus-wise Ho and He
  ho_locus <- summary(gi_pop)$Hobs
  he_locus <- summary(gi_pop)$Hexp
  locus_names <- locNames(gi_pop)

  het_df <- data.frame(
    locus = locus_names,
    Ho = ho_locus,
    He = he_locus,
    diff = ho_locus - he_locus
  )

  # Run Wilcoxon signed-rank test
  wilcox_result <- wilcox.test(het_df$Ho, het_df$He, paired = TRUE, alternative = "greater")

  # Save locus-wise CSV
  output_df <- het_df %>%
    mutate(direction = ifelse(diff > 0, "Ho > He", "Ho ≤ He"))

  write_csv(output_df, file.path(outdir, paste0(analysis_name, "_", pop_name, "_locus_heterozygosity.csv")))

  # Add summary row
  interpretation <- if (wilcox_result$p.value < 0.05) {
    "Significant excess of heterozygosity, suggests recent bottleneck"
  } else {
    "No significant excess, no strong evidence for recent bottleneck"
  }

  summary_table <- summary_table %>%
    add_row(
      population = pop_name,
      wilcoxon_W = wilcox_result$statistic,
      p_value = signif(wilcox_result$p.value, 4),
      interpretation = interpretation
    )

  # Add population label to het_df and bind to master
  het_df$population <- pop_name
  all_het_data <- bind_rows(all_het_data, het_df)
}

# Save summary table to CSV
write_csv(summary_table, file.path(outdir, paste0(analysis_name, "_bottleneck_summary_table.csv")))

#######################################################################################
## Individual Fis,Ho and Pop Fis
######################################################################################

## Compute individual-level Fis using existing heterozygosity data
fis_ind_df <- het_data %>%
  mutate(Fis = 1 - (heterozygosity / He)) %>%
  rename(Ho = heterozygosity) %>%
  select(individual, population, Ho, He, Fis)

## Convert population to factor with correct order
fis_ind_df$population <- factor(fis_ind_df$population, levels = unique(fis_ind_df$population))

## Prepare population-level overlay from pop_summary
pop_overlay <- pop_summary %>%
  select(pop, Fis) %>%
  mutate(pop = factor(pop, levels = levels(fis_ind_df$population)))

## Save to CSV
write.csv(fis_ind_df[order(fis_ind_df$population, fis_ind_df$individual), ],
          file = file.path(outdir, paste0(analysis_name, "_individual_Fis_diagnostics.csv")),
          row.names = FALSE)

## Plot individual-level Fis with population overlay
ggplot(fis_ind_df, aes(x = population, y = Fis)) +
  geom_boxplot(outlier.shape = NA, fill = "gray90", color = "black") +
  geom_jitter(width = 0.2, alpha = 0.6, color = "darkblue") +
  geom_point(data = pop_overlay, aes(x = pop, y = Fis), color = "red", shape = 18, size = 3) +
  geom_text(data = fis_ind_df %>% filter(Fis < -0.2 | Fis > 1),
            aes(label = individual), size = 2.5, vjust = -0.5, check_overlap = TRUE) +
  theme_minimal(base_size = 14) +
  labs(title = "Individual-level Fis by Population",
       subtitle = "Red diamonds = population-level Fis; labels = outliers",
       x = "Population", y = expression(italic(F[IS]))) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

## Save plot to PDF
ggsave(file.path(outdir, paste0(analysis_name, "_individual_Fis_boxplot.pdf")),
       width = 9, height = 6)


######################################################################
## Examine F statistics with dartR
######################################################################

# Filter Subpopulations with ≥5 samples
subpopstoinclude <- levels(Progal_gl4@other$ind.metrics$Subpop)[
  table(Progal_gl4@other$ind.metrics$Subpop) >= 5
]
Progal_fst <- Progal_gl4[Progal_gl4@other$ind.metrics$Subpop %in% subpopstoinclude, ]

# Store original pop assignments
original_pop <- pop(Progal_fst)

# Assign Subpop as population factor
pop(Progal_fst) <- Progal_fst@other$ind.metrics$Subpop

# Compute pairwise Fst with bootstrapping
pw <- gl.fst.pop(Progal_fst, nboots = 1000)

# Save raw Fst and p-values
write.csv(pw$Fsts, file = file.path(outdir, paste0(analysis_name, "_subpop_fst.csv")))
write.csv(pw$Pvalues, file = file.path(outdir, paste0(analysis_name, "_subpop_fst_pvalues.csv")))

# Symmetrize the Fst matrix
Fsts <- pw$Fsts
Fsts[upper.tri(Fsts)] <- t(Fsts)[upper.tri(Fsts)]

# Flatten and FDR-correct p-values
pvals_flat <- pw$Pvalues[lower.tri(pw$Pvalues)]
pvals_adj <- p.adjust(pvals_flat, method = "fdr")

# Rebuild adjusted p-value matrix
adj_pval_matrix <- matrix(NA, nrow = nrow(pw$Pvalues), ncol = ncol(pw$Pvalues),
                          dimnames = dimnames(pw$Pvalues))
adj_pval_matrix[lower.tri(adj_pval_matrix)] <- pvals_adj
adj_pval_matrix[upper.tri(adj_pval_matrix)] <- t(adj_pval_matrix)[upper.tri(adj_pval_matrix)]

# Annotate statistical and biological significance with color-coded labels
annot_matrix <- matrix(NA, nrow = nrow(Fsts), ncol = ncol(Fsts),
                       dimnames = dimnames(Fsts))
color_matrix <- matrix("black", nrow = nrow(Fsts), ncol = ncol(Fsts),
                       dimnames = dimnames(Fsts))

for (i in seq_len(nrow(Fsts))) {
  for (j in seq_len(ncol(Fsts))) {
    fst_val <- Fsts[i, j]
    pval <- adj_pval_matrix[i, j]

    if (!is.na(fst_val)) {
      label <- format(round(fst_val, 3), nsmall = 3)

      # Add significance star
      if (!is.na(pval) && pval < 0.05) {
        label <- paste0(label, "*")
      }

      # Assign color based on biological strength
      if (fst_val > 0.25) {
        color_matrix[i, j] <- "red"
      } else if (fst_val > 0.15 && fst_val <= 0.25) {
        color_matrix[i, j] <- "blue"
      } else {
        color_matrix[i, j] <- "black"
      }

      annot_matrix[i, j] <- label
    }
  }
}

# Replace diagonal NAs in annotation matrix with empty strings
diag(annot_matrix) <- ""

# Display interactively in RStudio
pheatmap(Fsts,
         color = colorRampPalette(c("white", "orange", "red"))(100),
         display_numbers = annot_matrix,
         number_color = "black",
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         fontsize_number = 12,
         fontsize = 12)

# Save to PNG
png(file = file.path(outdir, paste0(analysis_name, "_Subpop_Fst_heatmap_clean.png")),
    width = 800, height = 700, res = 120)

# Capture the pheatmap object
ph <- pheatmap(Fsts,
               color = colorRampPalette(c("white", "orange", "red"))(100),
               display_numbers = annot_matrix,
               number_color = "black",
               cluster_rows = FALSE,
               cluster_cols = FALSE,
               fontsize_number = 14,
               fontsize = 12,
               silent = TRUE)

dev.off()

# Draw the table to the PDF device
grid::grid.newpage()
grid::grid.draw(ph$gtable)

# Create enriched summary table of pairwise comparisons
summary_table <- data.frame(Pop1 = character(),
                            Pop2 = character(),
                            Fst = numeric(),
                            Pvalue = numeric(),
                            StatSig = character(),
                            BioSig = character(),
                            stringsAsFactors = FALSE)

for (i in seq_len(nrow(Fsts))) {
  for (j in seq_len(ncol(Fsts))) {
    if (i < j && !is.na(Fsts[i, j])) {
      fst_val <- Fsts[i, j]
      pval <- adj_pval_matrix[i, j]

      stat_sig <- if (!is.na(pval) && pval < 0.05) "Yes" else "No"
      bio_sig <- if (fst_val > 0.25) {
        "Very great"
      } else if (fst_val > 0.15) {
        "Great"
      } else if (fst_val > 0.05) {
        "Moderate"
      } else {
        "Little"
      }

      summary_table <- rbind(summary_table, data.frame(
        Pop1 = rownames(Fsts)[i],
        Pop2 = colnames(Fsts)[j],
        Fst = round(fst_val, 3),
        Pvalue = signif(pval, 3),
        StatSig = stat_sig,
        BioSig = bio_sig,
        stringsAsFactors = FALSE
      ))
    }
  }
}

# Save to CSV
write.csv(summary_table,
          file = file.path(outdir, paste0(analysis_name, "_Subpop_Fst_significance_summary.csv")),
          row.names = FALSE)
dev.off()

# Reset population assignments to original
pop(Progal_fst) <- original_pop

################################################################
# AMOVA to test within vs. between population variation
################################################################

library(poppr)

# Run multilevel AMOVA
amova_result <- poppr.amova(Progal_gl4, ~ Region/Subpop)

# View full structure
str(amova_result)

rand_test <- randtest(amova_result, nrepet = 1000)
plot(rand_test)

barplot(amova_result$componentsofcovariance$`%`,
        names.arg = c("Region", "Subpop", "Individuals", "Residual"),
        ylab = "Variance (%)")


# Extract components from amova_result
results_df <- amova_result$results
cov_df <- amova_result$componentsofcovariance
phi_df <- amova_result$statphi

# Add labels for clarity
results_df$Source <- c("Region", "Subpop", "Individuals", "Residual", "Total")
cov_df$Source <- c("Region", "Subpop", "Individuals", "Residual", "Total")
phi_df$Source <- c("Phi_RT (Region vs Total)",
                   "Phi_SR (Subpop vs Region)",
                   "Phi_IS (Individuals vs Subpop)",
                   "Phi_IT (Individuals vs Total)")

# Merge into one table
library(dplyr)
final_table <- results_df %>%
  left_join(cov_df, by = "Source") %>%
  full_join(phi_df, by = "Source")

# Reorder columns
final_table <- final_table %>%
  select(Source, Df, `Sum Sq`, `Mean Sq`, Sigma, `%`, Phi)

# Save as CSV
outfile <- file.path(outdir, "AMOVA_summary.csv")
write.csv(final_table, outfile, row.names = FALSE)



###################################################################
##Compare private alleles and allelic richness among pops and subpops using poppr
###################################################################
##Pairwise PAs and PA counts using dartR by site - only for interests
###################################################################
Priv_alleles <- gl.report.pa(Progal_gl4)
write.csv(Priv_alleles, file = file.path(outdir, paste0(analysis_name, "_priv_alleles.csv")), row.names = FALSE)
gl.report.pa(Progal_gl4)

library(poppr)

# Function to calculate rarefied private alleles at sites
rarefied_private_alleles <- function(genind_obj, n_iter = 1000) {
  pop_sizes <- table(pop(genind_obj))
  min_size <- min(pop_sizes)

  rarefied_counts <- matrix(0, nrow = length(pop_sizes), ncol = n_iter)
  rownames(rarefied_counts) <- names(pop_sizes)

  for (i in 1:n_iter) {
    sampled_inds <- unlist(lapply(names(pop_sizes), function(p) {
      inds <- indNames(genind_obj)[pop(genind_obj) == p]
      sample(inds, min_size)
    }))

    sub_genind <- genind_obj[sampled_inds, ]
    pa <- private_alleles(sub_genind, level = "pop", count.alleles = FALSE)
    rarefied_counts[, i] <- rowSums(pa)
  }

  rarefied_means <- rowMeans(rarefied_counts)
  return(list(all = rarefied_counts, means = round(rarefied_means, 2)))
}

# Calculate raw private alleles
private_raw <- private_alleles(genind_obj, level = "pop",count.alleles = FALSE)
raw_counts <- rowSums(private_raw)

# Calculate rarefied private alleles
rarefied_pa <- rarefied_private_alleles(genind_obj)
str(rarefied_pa)
rarefied_counts = rarefied_pa$means

# Combine into a summary table
private_summary <- data.frame(
  Population = names(raw_counts),
  Raw_Private_Alleles = raw_counts,
  Rarefied_Private_Alleles = rarefied_counts
)

# View the table
print(private_summary)

# Save to CSV
write.csv(private_summary,
          file = file.path(outdir, paste0(analysis_name, "_Private_Alleles_Summary.csv")),
          row.names = FALSE)
########
#Subpop PA counts and significance testing
########

library(poppr)
library(dplyr)
library(tidyr)
library(ggplot2)

# Set population level to Subpop
pop(genind_obj) <- genind_obj@other$ind.metrics$Subpop

# Modified rarefaction function to return full replicate matrix
rarefied_private_alleles <- function(genind_obj, n_iter = 1000) {
  pop_sizes <- table(pop(genind_obj))
  min_size <- min(pop_sizes)

  rarefied_counts <- matrix(0, nrow = length(pop_sizes), ncol = n_iter)
  rownames(rarefied_counts) <- names(pop_sizes)

  for (i in 1:n_iter) {
    sampled_inds <- unlist(lapply(names(pop_sizes), function(p) {
      inds <- indNames(genind_obj)[pop(genind_obj) == p]
      sample(inds, min_size)
    }))

    sub_genind <- genind_obj[sampled_inds, ]
    pa <- private_alleles(sub_genind, level = "pop", count.alleles = FALSE)
    rarefied_counts[, i] <- rowSums(pa)
  }

  return(rarefied_counts)  # Return full matrix
}

# Calculate raw private alleles
private_raw <- private_alleles(genind_obj, level = "pop", count.alleles = FALSE)
raw_counts <- rowSums(private_raw)

# Calculate rarefied private alleles (full matrix)
rarefied_matrix <- rarefied_private_alleles(genind_obj)
rarefied_means <- round(rowMeans(rarefied_matrix), 2)

# Combine into summary table
private_summary <- data.frame(
  Population = names(raw_counts),
  Raw_Private_Alleles = raw_counts,
  Rarefied_Private_Alleles = rarefied_means
)

# add key stats from bootstrapping
n_iter <- ncol(rarefied_matrix)

private_summary <- data.frame(
  Population = rownames(rarefied_matrix),
  Raw_Private_Alleles = raw_counts,
  Mean_Rarefied_Private_Alleles = round(rowMeans(rarefied_matrix), 2),
  SD_Rarefied_Private_Alleles = round(apply(rarefied_matrix, 1, sd), 2),
  Min_Rarefied_Private_Alleles = apply(rarefied_matrix, 1, min),
  Max_Rarefied_Private_Alleles = apply(rarefied_matrix, 1, max),
  CI_Lower_95 = round(rowMeans(rarefied_matrix) - 1.96 * apply(rarefied_matrix, 1, sd) / sqrt(n_iter), 2),
  CI_Upper_95 = round(rowMeans(rarefied_matrix) + 1.96 * apply(rarefied_matrix, 1, sd) / sqrt(n_iter), 2)
)

# Save summary
write.csv(private_summary,
          file = file.path(outdir, paste0(analysis_name, "_Subpop_Private_Alleles_Summary.csv")),
          row.names = FALSE)

# Reshape rarefied matrix into long format for testing and plotting
rarefied_long <- as.data.frame(t(rarefied_matrix)) %>%
  pivot_longer(cols = everything(), names_to = "Population", values_to = "Rarefied")

# Kruskal-Wallis test
kw_rarefied <- kruskal.test(Rarefied ~ Population, data = rarefied_long)

# Pairwise Wilcoxon test
pairwise_rarefied <- pairwise.wilcox.test(rarefied_long$Rarefied, rarefied_long$Population, p.adjust.method = "BH")

# Create test summary
test_summary <- data.frame(
  Metric = "Rarefied_Private_Alleles",
  `Kruskal-Wallis p-value` = round(kw_rarefied$p.value, 6)
)

# Save test results
write.csv(test_summary,
          file = file.path(outdir, paste0(analysis_name, "_Private_Allele_Significance.csv")),
          row.names = FALSE)

# View test results
print(test_summary)
print("Pairwise Wilcoxon for Rarefied:")
print(pairwise_rarefied)

# Boxplot of rarefied private allele counts
ggplot(rarefied_long, aes(x = Population, y = Rarefied)) +
  geom_boxplot(fill = "grey", color = "black", outlier.shape = NA) +
  geom_jitter(width = 0.2, color = "steelblue", size = 2, alpha = 0.7) +
  labs(title = "Rarefied Private Allele Counts by Population",
       y = "Rarefied Private Alleles",
       x = "Population") +
  theme_minimal()

########################################################################
# Genetic Diversity: Richness, Heterozygosity, and Spatial Visualization
########################################################################

# Load required libraries
library(hierfstat)
library(tidyr)
library(dplyr)
library(ggplot2)
library(viridis)
library(adegenet)
library(dartR)
library(ggrepel)

# Coordinates for populations
coords <- data.frame(
  Subpop = c("DDE", "DDT1", "DDT2", "DDW", "HPCW", "HPSE", "HPNW", "HPNE", "HPSW"),
  lon = c(147.342751, 147.330196, 147.273053, 147.310000, 146.881097, 146.957681,
          146.903235, 146.941927, 146.872458),
  lat = c(-38.227805, -38.227797, -38.221833, -38.225000, -38.210578, -38.192701,
          -38.17515, -38.176151, -38.24993)
) %>%
  mutate(
    lon_offset = lon + c(0.01, -0.01, 0.01, -0.01, -0.015, 0.015, -0.015, 0.01, -0.01),
    lat_offset = lat + c(0.005, -0.005, 0.005, -0.005, 0.005, -0.005, 0.005, -0.005, 0.005)
  )

# Rarefied allelic richness
min_n <- min(table(myhf$pop))
ar_out <- allelic.richness(myhf, min.n = min_n)
ar_clean <- ar_out$Ar[complete.cases(ar_out$Ar), ]

ar_df <- data.frame(
  population = colnames(ar_clean),
  allelic_richness = colMeans(ar_clean, na.rm = TRUE)
)

# Pull uHe directly from pop_summary and rename for clarity
uHe_df <- pop_summary %>%
  select(pop, uHe) %>%
  rename(population = pop, `Unbiased heterozygosity` = uHe)

# Sample sizes
pop_sizes <- table(myhf$pop)
size_df <- data.frame(population = names(pop_sizes), sample_size = as.numeric(pop_sizes))

# Rarefied private alleles (from earlier rarefaction matrix)
rarefied_matrix <- rarefied_private_alleles(genind_obj)
private_df <- data.frame(
  population = rownames(rarefied_matrix),
  private_alleles = round(rowMeans(rarefied_matrix), 2)
)

# Merge all metrics
div_df <- ar_df %>%
  left_join(uHe_df, by = "population") %>%
  left_join(size_df, by = "population") %>%
  left_join(private_df, by = "population") %>%
  left_join(coords, by = c("population" = "Subpop"))

# Rename for plotting
div_df <- div_df %>%
  rename(pop_label = population)

# Reshape allelic richness for boxplot and density
ar_long <- pivot_longer(ar_clean, cols = everything(), names_to = "Population", values_to = "Richness")

# Save ar_df to CSV in outdir
write.csv(ar_df,
          file = file.path(outdir, paste0(analysis_name, "_mean_allelic_richness.csv")),
          row.names = FALSE)

########################################################################
# Plot 1: Bar chart comparing richness and unbiased heterozygosity
########################################################################

div_long <- pivot_longer(div_df, cols = c("allelic_richness", `Unbiased heterozygosity`),
                         names_to = "Metric", values_to = "Value")

p1 <- ggplot(div_long, aes(x = pop_label, y = Value, fill = Metric)) +
  geom_col(position = "dodge") +
  geom_text(aes(label = round(Value, 2)), position = position_dodge(width = 0.9),
            vjust = -0.5, size = 3.5) +
  scale_fill_manual(values = c(allelic_richness = "#99CCFF", `Unbiased heterozygosity` = "#FF9999")) +
  theme_minimal(base_size = 14) +
  labs(title = "Genetic Diversity Metrics per Population",
       x = "Population", y = "Value", fill = "Metric") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(filename = file.path(outdir, "diversity_bar_comparison.png"), plot = p1,
       width = 10, height = 6, dpi = 300)

########################################################################
# Plot 2: Boxplot of richness across loci
########################################################################

p2 <- ggplot(ar_long, aes(x = Population, y = Richness)) +
  geom_boxplot(fill = "#66C2A5", outlier.size = 0.5) +
  theme_minimal(base_size = 14) +
  labs(title = "Distribution of Rarefied Allelic Richness Across Loci",
       x = "Population", y = "Allelic Richness (per locus)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(filename = file.path(outdir, "richness_boxplot.png"), plot = p2,
       width = 10, height = 6, dpi = 300)

########################################################################
# Plot 3: Density plot of richness distributions
########################################################################

p3 <- ggplot(ar_long, aes(x = Richness, fill = Population)) +
  geom_density(alpha = 0.4) +
  theme_minimal(base_size = 14) +
  labs(title = "Density of Rarefied Allelic Richness Across Loci",
       x = "Allelic Richness", y = "Density") +
  scale_fill_viridis_d(option = "C")

ggsave(filename = file.path(outdir, "richness_density_plot.png"), plot = p3,
       width = 10, height = 6, dpi = 300)

########################################################################
# Plot 4: Spatial map of richness and unbiased heterozygosity
########################################################################

p4 <- ggplot(div_df, aes(x = lon_offset, y = lat_offset)) +
  geom_point(aes(size = allelic_richness, color = `Unbiased heterozygosity`), alpha = 0.8) +
  geom_text(aes(label = pop_label), nudge_y = 0.002, size = 3.5) +
  scale_size_continuous(name = "Allelic Richness", range = c(3, 8)) +
  scale_color_viridis_c(name = "Unbiased Heterozygosity", option = "D") +
  theme_minimal(base_size = 14) +
  labs(title = "Spatial Distribution of Genetic Diversity",
       x = "Longitude", y = "Latitude")

ggsave(filename = file.path(outdir, "spatial_diversity_map.png"), plot = p4,
       width = 10, height = 8, dpi = 300)

########################################################################
# Plot 5: Spatial map with private alleles
########################################################################

# Function to generate horizontally stretched and more vertically squashed cloud of points
generate_cloud <- function(center_lon, center_lat, n_points, radius = 0.02) {
  angles <- runif(n_points, 0, 2 * pi)
  radii <- runif(n_points, 0, 1) * radius
  # Apply geometric distortion: stretch E-W, squash N-S harder
  lon_jitter <- center_lon + (radii * cos(angles)) * 1.7 / cos(center_lat * pi / 180)
  lat_jitter <- center_lat + (radii * sin(angles)) * 0.3
  data.frame(lon_jitter = lon_jitter, lat_jitter = lat_jitter)
}

# Generate private allele cloud data
pa_cloud_list <- lapply(1:nrow(div_df), function(i) {
  n <- div_df$private_alleles[i]
  if (n > 0) {
    cloud <- generate_cloud(div_df$lon_offset[i], div_df$lat_offset[i], n)
    cloud$uHe <- div_df$`Unbiased heterozygosity`[i]
    cloud$pop <- div_df$pop_label[i]
    return(cloud)
  } else {
    return(NULL)
  }
})

# Combine all clouds into one data frame
pa_points <- do.call(rbind, pa_cloud_list)


p5 <- ggplot() +
  geom_point(data = pa_points, aes(x = lon_jitter, y = lat_jitter, color = uHe),
             size = 0.25, alpha = 0.5) +

  geom_point(data = div_df, aes(x = lon_offset, y = lat_offset,
                                size = allelic_richness, fill = `Unbiased heterozygosity`),
             shape = 21, color = "black", stroke = 0.3, alpha = 0.9) +

  geom_text_repel(data = div_df, aes(x = lon_offset, y = lat_offset,
                                     label = paste0(pop_label, "\nPA=", round(private_alleles))),
                  size = 3.5, max.overlaps = Inf, box.padding = 0.5, point.padding = 0.5) +

  # Lock breaks to fixed values and format to 2 decimals
  scale_size_continuous(
    name = "Allelic Richness",
    range = c(3, 8),
    limits = c(1.26, 1.44),
    breaks = c(1.27, 1.29, 1.30, 1.37, 1.39, 1.41, 1.42, 1.43),
    labels = scales::number_format(accuracy = 0.01)
  ) +

  scale_fill_viridis_c(name = "uHe", option = "D") +
  scale_color_viridis_c(name = "uHe", option = "D", guide = "none") +

  theme_minimal(base_size = 14) +
  labs(title = "Spatial Distribution of Genetic Diversity with Private Alleles",
       x = "Longitude", y = "Latitude")

ggsave(filename = file.path(outdir, paste0(analysis_name, "_spatial_diversity_private_alleles_offset.png")),
       plot = p5, width = 10, height = 8, dpi = 300)

########################################################################
# Structure plot and geo pie chart with subpopulation alignment
########################################################################

# Extract individual IDs and subpopulation labels from genlight
individual_labels <- indNames(Progal_gl4)
ind_metrics <- Progal_gl4$other$ind.metrics
match_indices <- match(individual_labels, rownames(ind_metrics))
stopifnot(!any(is.na(match_indices)))
subpop_labels <- as.character(ind_metrics$Subpop)[match_indices]
stopifnot(length(subpop_labels) == length(individual_labels))
stopifnot(!any(is.na(subpop_labels)))

# Run sNMF and extract Q-matrix
geno_matrix <- as.matrix(Progal_gl4)
write.geno(geno_matrix, "progal.geno")
project <- snmf("progal.geno", K = 1:10, repetitions = 10, entropy = TRUE, project = "new")

# Plot cross-entropy with custom color
plot(project, col = "steelblue", pch = 19)

# Extract Q-matrix for K = 5, run = 1
qmatrix <- Q(project, K = 5, run = 1)
qmatrix <- qmatrix[, c("V1", "V2", "V3", "V4", "V5")]

# Define cluster colours
cluster_colours <- c(
  V1 = "#E41A1C",
  V2 = "#B2A02F",
  V3 = "#1B9E77",
  V4 = "#00CED1",
  V5 = "#BC80BD"
)

# Combine Q-matrix with individual and subpopulation labels
qmatrix_df <- as.data.frame(qmatrix)
qmatrix_df$Individual <- individual_labels
qmatrix_df$Subpop <- subpop_labels

# Force consistent column names and order
cluster_order <- paste0("V", 1:5)
colnames(qmatrix) <- cluster_order
qmatrix <- qmatrix[, cluster_order]

# # Determine dominant cluster and sort individuals
# dominant_cluster <- apply(qmatrix, 1, which.max)
# sorted_indices <- order(dominant_cluster)
#
# # Reorder qmatrix_df for combined plot
# df_combined_sorted <- qmatrix_df[sorted_indices, ]
# df_combined_sorted$Individual <- factor(individual_labels[sorted_indices], levels = individual_labels[sorted_indices])
# df_combined_sorted$Subpop <- subpop_labels[sorted_indices]

# Sort individuals by Subpop
sorted_indices <- order(subpop_labels)
df_combined_sorted <- qmatrix_df[sorted_indices, ]

# Sort individuals by Subpop and preserve order
df_combined_sorted$Individual <- factor(df_combined_sorted$Individual,
                                        levels = df_combined_sorted$Individual)
df_combined_sorted$Subpop <- factor(df_combined_sorted$Subpop,
                                    levels = unique(df_combined_sorted$Subpop))
#  Pivot to long format
df_long_comb <- pivot_longer(df_combined_sorted,
                             cols = starts_with("V"),
                             names_to = "Cluster",
                             values_to = "Proportion")

# Plot with Subpop-based x-axis blocks
structure_plot_comb <- ggplot(df_long_comb, aes(x = Individual, y = Proportion, fill = Cluster)) +
  geom_bar(stat = "identity", width = 1) +
  facet_grid(~Subpop, scales = "free_x", space = "free_x") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.spacing = unit(0.2, "lines"),
        strip.text = element_text(size = 10),
        strip.background = element_blank()) +
  labs(x = "Individuals grouped by Subpopulation",
       y = "Ancestry Proportion",
       fill = "Cluster") +
  scale_fill_manual(values = cluster_colours)

ggsave(filename = file.path(outdir, "structure_plot_by_subpop_blocks.png"),
       plot = structure_plot_comb, width = 16, height = 6, dpi = 300)


# Pivot and plot combined structure plot (sorted)
df_long_comb <- pivot_longer(df_combined_sorted, cols = starts_with("V"), names_to = "Cluster", values_to = "Proportion")
structure_plot_comb <- ggplot(df_long_comb, aes(x = Individual, y = Proportion, fill = Cluster)) +
  geom_bar(stat = "identity") +
  theme_minimal() +
  theme(axis.text.x = element_blank()) +
  labs(x = "Individuals (sorted by subpopulation)", y = "Ancestry Proportion", fill = "Cluster") +
  scale_fill_manual(values = cluster_colours)
plot(structure_plot_comb)

ggsave(filename = file.path(outdir, "structure_plot_combined_sorted.png"),
       plot = structure_plot_comb, width = 16, height = 6, dpi = 300)

# Sorted structure plot
dominant_cluster <- apply(qmatrix, 1, which.max)
sorted_indices <- order(dominant_cluster)
df_sorted <- qmatrix_df[sorted_indices, ]
df_sorted$Individual <- factor(individual_labels[sorted_indices], levels = individual_labels[sorted_indices])
df_sorted$Subpop <- subpop_labels[sorted_indices]
df_long_sorted <- pivot_longer(df_sorted, cols = starts_with("V"), names_to = "Cluster", values_to = "Proportion")
structure_plot <- ggplot(df_long_sorted, aes(x = Individual, y = Proportion, fill = Cluster)) +
  geom_bar(stat = "identity") +
  facet_wrap(~Subpop, scales = "free_x") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    plot.margin = margin(5, 10, 5, 10)
  ) +
  labs(x = "Individuals (sorted by dominant cluster)", y = "Ancestry Proportion", fill = "Cluster") +
  scale_fill_manual(values = cluster_colours)
ggsave(filename = file.path(outdir, "structure_plot_K5_faceted.png"),
       plot = structure_plot, width = 22, height = 8, dpi = 300)

# Coordinates for geo pie chart
coords <- data.frame(
  Subpop = c("DDE", "DDT1", "DDT2", "DDW", "HPCW", "HPSE", "HPNW", "HPNE", "HPSW"),
  lon = c(147.342751, 147.330196, 147.273053, 147.310000, 146.881097, 146.957681,
          146.903235, 146.941927, 146.872458),
  lat = c(-38.227805, -38.227797, -38.221833, -38.225000, -38.210578, -38.192701,
          -38.17515, -38.176151, -38.24993)
) %>%
  mutate(
    lon_offset = lon + c(0.01, -0.01, 0.01, -0.01, -0.015, 0.015, -0.015, 0.01, -0.01),
    lat_offset = lat + c(0.005, -0.005, 0.005, -0.005, 0.005, -0.005, 0.005, -0.005, 0.005)
  )

# Aggregate Q-matrix by subpopulation
qmatrix_avg <- qmatrix_df %>%
  group_by(Subpop) %>%
  summarise(across(starts_with("V"), mean), .groups = "drop")

# Join coordinates with averaged Q-matrix
coords$Subpop <- as.character(coords$Subpop)
qmatrix_avg$Subpop <- as.character(qmatrix_avg$Subpop)
df_map <- left_join(coords, qmatrix_avg, by = "Subpop") %>%
  mutate(ID = row_number())

# Convert offset coordinates to sf and transform to Web Mercator
df_map_sf <- st_as_sf(df_map, coords = c("lon_offset", "lat_offset"), crs = 4326) %>%
  st_transform(crs = 3857)
df_map <- df_map_sf %>%
  mutate(
    lon_offset = st_coordinates(.)[, 1],
    lat_offset = st_coordinates(.)[, 2]
  ) %>%
  st_drop_geometry()

# Transform original coordinates for leader lines
df_leaders <- st_as_sf(df_map, coords = c("lon", "lat"), crs = 4326) %>%
  st_transform(crs = 3857) %>%
  mutate(
    lon_true = st_coordinates(.)[, 1],
    lat_true = st_coordinates(.)[, 2]
  ) %>%
  st_drop_geometry()
df_map <- left_join(df_map, df_leaders[, c("Subpop", "lon_true", "lat_true")], by = "Subpop")

# Reshape to long format for pie chart plotting
df_long <- df_map %>%
  pivot_longer(cols = starts_with("V"), names_to = "Cluster", values_to = "Proportion")

# Calculate bounding box with buffer
buffer <- 5000
xlim <- range(df_map$lon_offset, na.rm = TRUE) + c(-buffer, buffer)
ylim <- range(df_map$lat_offset, na.rm = TRUE) + c(-buffer, buffer)

# Build geo pie chart
p <- ggplot() +
  annotation_map_tile(type = "osm", zoom = 12) +
  geom_segment(
    data = df_map,
    aes(x = lon_true, y = lat_true, xend = lon_offset, yend = lat_offset),
    color = "grey40", linewidth = 0.3
  ) +
  geom_arc_bar(
    data = df_long,
    aes(
      x0 = lon_offset, y0 = lat_offset,
      r0 = 0, r = 1500,
      amount = Proportion,
      fill = Cluster,
      group = ID
    ),
    stat = "pie",
    linewidth = 0.2
  ) +
  geom_text(
    data = df_map,
    aes(x = lon_offset, y = lat_offset, label = Subpop),
    size = 3.5,
    fontface = "bold",
    color = "black",
    nudge_y = 2000
  ) +
  annotation_scale(location = "bl", width_hint = 0.3) +
  annotation_north_arrow(location = "tl", style = north_arrow_fancy_orienteering) +
  coord_sf(xlim = xlim, ylim = ylim, expand = FALSE, crs = 3857) +
  theme_minimal() +
  labs(
    title = "Genetic Structure by Subpopulation",
    fill = "Cluster",
    x = "Longitude",
    y = "Latitude"
  ) +
  scale_fill_manual(values = cluster_colours)

plot(p)

ggsave(filename = file.path(outdir, "genetic_structure_map.png"), plot = p,
       width = 10, height = 8, dpi = 300)

##################################################################
## Relatedness - Identity by Descent and basis for kinship analysis
##################################################################
## Load filtered genlight. This is useful to save time when you come back to
##  an analysis - skip if you've just done the filtering.
readRDS(file = file.path("temp",paste0(analysis_name,"_filtered.rds.gz")))

## Data conversion from a genlight object to gds format
## Data conversion from a genlight object to GDS format

snpgdsClose(genofile)

if (file.exists(gdsfile)) {
  message("Existing GDS file found. Removing...")
  file.remove(gdsfile)
}
# Define full path
gdsfile <- file.path(outdir, gdsname)

if (file.exists(gdsfile)) {
  message("Existing GDS file found. Removing...")
  file.remove(gdsfile)
}

# Now run conversion
gl2gds(Progal_gl4, outpath = outdir, outfile = gdsname)

## Open the GDS file for analysis with SNPRelate
genofile <- snpgdsOpen(gdsfile)

## Specify samples and SNPs
sample.id <- read.gdsn(index.gdsn(genofile, "sample.id"))
sampleset.id <- sample.id
snp.id <- read.gdsn(index.gdsn(genofile, "snp.id"))
snpset.id <- snp.id

## Estimate IBD coefficients
ibd <- snpgdsIBDMLE(genofile,
                    sample.id = sampleset.id,
                    snp.id = snpset.id,
                    maf = 0.05,
                    missing.rate = 0.05,
                    num.thread = 2,
                    autosome.only = FALSE)

# Save IBD results
saveRDS(ibd, file = file.path("temp", paste0(analysis_name, "_filtered_ibd.rds.gz")),
        compress = "gzip")

## Make a data.frame
ibd.coeff <- snpgdsIBDSelection(ibd)
write.csv(ibd.coeff, file.path(outdir, paste0(analysis_name, "_filtered_ibd.csv")))

# Quick checks
head(ibd.coeff)
hist(ibd.coeff$kinship, breaks = 50)
table(ibd.coeff$kinship > 0.45)
ibd.coeff[ibd.coeff$kinship > 0.1, ]

## Kinship plots
plot(ibd.coeff$k0, ibd.coeff$k1, xlim = c(0, 1), ylim = c(0, 1),
     xlab = "k0", ylab = "k1", main = "All samples (MoM)")
lines(c(0, 1), c(1, 0), col = "red", lty = 2)

plot(1 - ibd.coeff$k1 - ibd.coeff$k0, ibd.coeff$k1, xlim = c(0, 1), ylim = c(0, 1),
     xlab = "k2", ylab = "k1", main = "All samples (MoM)")
lines(c(0, 1), c(1, 0), col = "red", lty = 2)

## Convert to a square kinship matrix
x <- matrix(NA, nrow = length(sampleset.id), ncol = length(sampleset.id))
rownames(x) <- sampleset.id
colnames(x) <- sampleset.id
x[lower.tri(x)] <- ibd.coeff$kinship
x <- t(x)
x[lower.tri(x)] <- ibd.coeff$kinship

## Heatmap with dendrogram
myggdendro <- as.dendrogram(hclust(dist(Progal_gl4), method = "single"))
order.dendrogram(myggdendro)

dist_matrix <- as.matrix(dist(Progal_gl4[order.dendrogram(myggdendro)]))
my_hclust <- as.hclust(myggdendro)

pheatmap(dist_matrix,
         color = colorRampPalette(c("white", "blue", "red"))(100),
         cluster_rows = my_hclust,
         cluster_cols = my_hclust,
         filename = file.path(outdir, paste0(analysis_name, "_IBD_heatmap_with_dendro.pdf")),
         width = 14, height = 12)

## Close GDS file
snpgdsClose(genofile)

#####################################################################
##    IBD Dendrogram heatmap final version at subpopulation level only
#####################################################################

# Load required libraries
library(dplyr)
library(tidyr)
library(pheatmap)
library(RColorBrewer)

# Step 1: Create lookup table
subpop_lookup <- data.frame(ID = sampleset.id, Subpop = subpop_vector)

# Step 2: Merge subpopulation info into IBD pairs
ibd_subpop <- ibd.coeff %>%
  left_join(subpop_lookup, by = c("ID1" = "ID")) %>%
  rename(Subpop1 = Subpop) %>%
  left_join(subpop_lookup, by = c("ID2" = "ID")) %>%
  rename(Subpop2 = Subpop)

# Step 3: Ensure all subpopulation pairs are present
all_subpops <- unique(subpop_vector)
subpop_pairs <- expand.grid(Subpop1 = all_subpops, Subpop2 = all_subpops)

# Step 4: Aggregate mean kinship per subpopulation pair
mean_kinship_subpop <- ibd_subpop %>%
  group_by(Subpop1, Subpop2) %>%
  summarise(mean_kinship = mean(kinship, na.rm = TRUE), .groups = "drop") %>%
  right_join(subpop_pairs, by = c("Subpop1", "Subpop2"))  # fill in missing pairs

# Step 5: Convert to square matrix
kinship_matrix_subpop <- mean_kinship_subpop %>%
  pivot_wider(names_from = Subpop2, values_from = mean_kinship) %>%
  column_to_rownames("Subpop1") %>%
  as.matrix()

# Step 6: Define color palette
heat_colors <- colorRampPalette(rev(brewer.pal(8, "RdYlBu")))(100)

# Step 7: Round values for display
mat_rounded <- round(kinship_matrix_subpop, 3)

# Step 8: Save heatmap
png(filename = file.path(outdir, paste0(analysis_name, "_subpop_IBD_heatmap_complete.png")),
    width = 800, height = 800, res = 150)

# Step 9: Plot heatmap
pheatmap(
  kinship_matrix_subpop,
  color = heat_colors,
  display_numbers = mat_rounded,
  number_color = "black",
  fontsize_number = 10,
  border_color = NA,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  na_col = "grey90"  # Show missing values as light grey
)

dev.off()

dev.off()

##########################################################################

# if(TRUE){
#   myorder <- order.dendrogram(myggdendro)[order(Progal_gl4$pop[order.dendrogram(myggdendro)])]
# } else {
#   myorder <- order.dendrogram(myggdendro)
# }
#
# ibd.heatmap <- heatmap(x[myorder,myorder],
#                        Rowv = NA, Colv = NA, symm = T, revC = T,
#                        scale = "none",cexRow = 0.5,cexCol = 0.5,)
#
# pdf(file.path(outdir,paste0(analysis_name,"_ibd_heatmap.pdf")),11,11)
# ibd.heatmap <- heatmap(x[myorder,myorder],
#                        Rowv = NA, Colv = NA, symm = T, revC = T,
#                        scale = "none",cexRow = 0.5,cexCol = 0.5)
# # Doesn't work - dendro only, no heatmap
# ggsave(file.path(outdir,paste0(analysis_name,"Dendro_heatmap.pdf")))
#
# dev.off()

# if(TRUE){
#   myorder <- order.dendrogram(myggdendro)[order(Progal_gl4$pop[order.dendrogram(myggdendro)])]
# } else {
#   myorder <- order.dendrogram(myggdendro)
# }
#
#
# ibd.heatmap <- heatmap(x[myorder,myorder],
#                        Rowv = NA, Colv = NA, symm = T, revC = T,
#                        scale = "none",cexRow = 0.5,cexCol = 0.5)
# # Doesn't work - Dendro, no heatmap
# ggsave(file.path(outdir,paste0(analysis_name,"Dendro_heatmap.pdf")))
#
# dev.off()
#
# ibd.heatframe=as.data.frame(x) %>%
#   mutate(ID2=rownames(x)) %>%
#   pivot_longer(cols=-starts_with("ID2"),
#                names_to = "ID1",
#                values_to = "kinship")

#######Issues with metadata files being empty. Need to rerun analysis to see if I can
#repopulate it, or find another work around by including the genlight, or something...
# ibd.heatframe$p1=metadata1$pop[match(ibd.heatframe$ID1,metadata1$id)]
# ibd.heatframe$p2=metadata1$pop[match(ibd.heatframe$ID2,metadata1$id)]
#
# ibd.heatframe$ID1=factor(ibd.heatframe$ID1,
#                          levels=rev(Progal_gl4$ind.names[myorder])) # seems to make no difference
# ibd.heatframe$ID2=factor(ibd.heatframe$ID2,
#                          levels=rev(Progal_gl4$ind.names[myorder])) # seems to make no difference
#
# # levels(ibd.heatframe$ID1)=rev(Progal_gl4$ind.names[myorder])
# # str(ibd.heatframe$ID1)
#
# p=ibd.heatframe %>%
#   ggplot(aes(ID2,ID1,fill=kinship))+
#   geom_tile()+
#   facet_grid(p1~p2, switch=NULL,scales = "free", space = "free",
#              as.table=F)
#
# p
# p1=p + theme(axis.text.x=element_text(angle=90,size = 5))+
#   labs(x=NULL,y=NULL)+
#   scale_fill_gradient(low="white",high="blue")
# p1
#
# ggsave(file.path(outdir,paste0(analysis_name,"_ibd_heatmap_grouped.pdf")),width = 15,height = 14.5)
#
# p1+theme(axis.ticks.x = element_blank(),
#          axis.text.x = element_blank(),
#          axis.ticks.y = element_blank(),
#          axis.text.y = element_blank())
#
# ggsave(file.path(outdir,paste0(analysis_name,"_ibd_heatmap_grouped_noIDs.pdf")),width = 7.5,height = 7)

# IBD Neighbour-Joining Tree of Relationships
##########################################################################

# Load required libraries
library(dplyr)
library(tidyr)
library(ape)
library(ggtree)
library(ggplot2)

# Step 1: Build symmetric IBD matrix (1 - k0)
ibd_long <- ibd_subpop %>%
  mutate(IBD = 1 - k0) %>%
  select(ID1, ID2, IBD)

ibd_sym <- bind_rows(
  ibd_long,
  ibd_long %>% rename(ID1 = ID2, ID2 = ID1)
)

all_ids <- unique(c(ibd_sym$ID1, ibd_sym$ID2))
diag_df <- data.frame(ID1 = all_ids, ID2 = all_ids, IBD = NA_real_)
ibd_sym <- bind_rows(ibd_sym, diag_df)

ibd_matrix <- ibd_sym %>%
  complete(ID1 = all_ids, ID2 = all_ids, fill = list(IBD = 0)) %>%
  pivot_wider(names_from = ID2, values_from = IBD) %>%
  column_to_rownames("ID1") %>%
  as.matrix()

# Step 1.5: Remove rows/columns with any NA values
valid_ids <- rownames(ibd_matrix)[rowSums(is.na(ibd_matrix)) == 0]
ibd_matrix <- ibd_matrix[valid_ids, valid_ids]

# Step 2: Convert to distance matrix
dist_ibd <- stats::as.dist(1 - ibd_matrix)

# Step 3: Build neighbor-joining tree
nj_tree <- nj(dist_ibd)

# Step 4: Prepare subpopulation mapping
subpop_map <- ibd_subpop %>%
  select(ID1, Subpop1) %>%
  distinct() %>%
  rename(label = ID1, Subpop = Subpop1) %>%
  filter(label %in% nj_tree$tip.label)

# Step 5: Define your custom colorblind-friendly palette
cb_palette_16 <- c(
  "#332288", "#88CCEE", "#44AA99", "#117733", "#999933", "#DDCC77",
  "#661100", "#CC6677", "#882255", "#AA4499", "#DDDDDD", "#000000",
  "#004488", "#997700", "#AA7700", "#EE7733"
)

subpops <- levels(Progal_gl4@pop)  # or unique(subpop_map$Subpop)
pt_colors_named <- setNames(cb_palette_16[1:length(subpops)], subpops)
pt_colors_named["HPSW"] <- "#000000"
pt_colors_named["HPCW"] <- "#EE7733"

subpop_map <- bind_rows(
  subpop_map,
  data.frame(label = "HP-9-20", Subpop = "HPCW")
)

# Step 6: Group tips by subpopulation
otu_groups <- subpop_map %>%
  group_by(Subpop) %>%
  summarise(tips = list(label), .groups = "drop") %>%
  deframe()

nj_tree_grouped <- groupOTU(nj_tree, otu_groups)

# Step 7: Initialize plot
nj_tree_collapsed_plot <- ggtree(nj_tree_grouped, layout = "unrooted") %<+% subpop_map +
  geom_tippoint(aes(color = Subpop), size = 2)


# Step 8: Plot full uncollapsed tree
nj_tree_uncollapsed_plot <- ggtree(nj_tree_grouped, layout = "unrooted") %<+% subpop_map +
  geom_tippoint(aes(color = Subpop), size = 2) +
  scale_color_manual(values = pt_colors_named) +
  theme(legend.position = "right") +
  ggtitle("Unrooted Neighbor-Joining Tree (Full Subpopulation Detail)")

plot(nj_tree_uncollapsed_plot)

# Step 9: Save the plot to your output directory
ggsave(filename = file.path(outdir, "NJ_tree_uncollapsed.png"),
       plot = nj_tree_uncollapsed_plot,
       width = 8, height = 8, dpi = 300)

######################################################################
## Spatial genetic structure Genetic Networks and Spatial autocorrelation
######################################################################

############################################################################
#Script to export edges and nodes into line and point shapefile feature classes for use
#in ArcGIS. Kinship descriptors included as an attribute for symbolising in Arc.
#####################################################################################

# Load Required Libraries
library(sf)
library(dplyr)
library(readr)

### Load Kinship Data (No Filtering) ###
kinship_data <- ibd.coeff

### Load Individual Geographic Data ###
geo_data <- data.frame(
  ID = as.character(Progal_gl4@other$ind.metrics$id),
  X = Progal_gl4@other$latlon$lon,
  Y = Progal_gl4@other$latlon$lat
)

### Remove Missing Values ###
geo_data <- geo_data %>% drop_na(X, Y)
kinship_data <- kinship_data %>% drop_na(ID1, ID2)  # No filtering ensures all edges remain intact.

### Assign Kinship Relationship Categories ###
kinship_data <- kinship_data %>%
  mutate(relationship = case_when(
    kinship >= 0.48 ~ "Clone / Identical Twin",
    kinship >= 0.25 ~ "Full Siblings / Parent-Child",
    kinship >= 0.125 ~ "Half-Siblings / Grandparent-Grandchild",
    kinship >= 0.0625 ~ "First Cousins",
    kinship >= 0.03125 ~ "First Cousins once removed",
    kinship >= 0.015625 ~ "Second Cousins",
    TRUE ~ "Distant / Weak Kinship"
  ))

### Create Node Data ###
nodes <- geo_data %>%
  st_as_sf(coords = c("X", "Y"), crs = 4326)  # Convert to spatial format (WGS 84)

### Create Edge Data (Kinship Relationships) ###
edges <- kinship_data %>%
  rowwise() %>%
  mutate(geometry = st_sfc(st_linestring(
    matrix(c(geo_data$X[match(ID1, geo_data$ID)], geo_data$Y[match(ID1, geo_data$ID)],
             geo_data$X[match(ID2, geo_data$ID)], geo_data$Y[match(ID2, geo_data$ID)]),
           ncol = 2, byrow = TRUE)
  ), crs = 4326)) %>%
  ungroup() %>%
  select(ID1, ID2, kinship, relationship, geometry) %>%
  st_as_sf()

### Ensure CRS Consistency ###
st_crs(nodes) <- 4326
st_crs(edges) <- 4326

# Define full paths
nodes_shp <- file.path(outdir, "_kinship_nodes_all.shp")
nodes_csv <- file.path(outdir, "_kinship_nodes_all.csv")
edges_shp <- file.path(outdir, "_kinship_edges_all.shp")
edges_csv <- file.path(outdir, "_kinship_edges_all.csv")
edges_geojson <- file.path(outdir, "_kinship_network_all.geojson")

# Write files
st_write(nodes, nodes_shp, delete_layer = TRUE)
write_csv(nodes, nodes_csv)

st_write(edges, edges_shp, delete_layer = TRUE)
write_csv(edges, edges_csv)

# Clean up GeoJSON export
edges_clean <- edges %>%
  mutate(across(where(is.factor), as.character)) %>%
  st_as_sf()

if (file.exists(edges_geojson)) {
  file.remove(edges_geojson)
}

st_write(edges_clean, edges_geojson)

##########################################################################
# Kinship summary data and plot for metapopulation
##########################################################################

# Add Subpop info to geo_data
geo_data <- geo_data %>%
  mutate(Subpop = Progal_gl4@other$ind.metrics$Subpop)

# Merge Subpop info into kinship_data for both individuals
kinship_subpop <- kinship_data %>%
  left_join(geo_data %>% select(ID, Subpop), by = c("ID1" = "ID")) %>%
  rename(Subpop1 = Subpop) %>%
  left_join(geo_data %>% select(ID, Subpop), by = c("ID2" = "ID")) %>%
  rename(Subpop2 = Subpop)

# Filter for within-subpopulation kinship pairs
kinship_within_subpop <- kinship_subpop %>%
  filter(Subpop1 == Subpop2) %>%
  mutate(Subpop = Subpop1)

# Calculate mean kinship per Subpop
kinship_summary_subpop <- kinship_within_subpop %>%
  group_by(Subpop) %>%
  summarise(mean_kinship = mean(kinship, na.rm = TRUE),
            n_pairs = n()) %>%
  arrange(desc(mean_kinship)) %>%
  mutate(Subpop_label = paste0(Subpop, " (", n_pairs, ")"))

# Save summary table
summary_subpop_csv <- file.path(outdir, "_kinship_summary_by_subpop.csv")
write_csv(kinship_summary_subpop, summary_subpop_csv)

# Define the colourblind-friendly palette
cb_palette_16 <- c(
  "#332288", "#88CCEE", "#44AA99", "#117733", "#999933", "#DDCC77",
  "#661100", "#CC6677", "#882255", "#AA4499", "#DDDDDD", "#000000",
  "#004488", "#997700", "#AA7700", "#EE7733"
)

# Assign colors to subpopulations
subpops <- levels(Progal_gl4@pop)
pt_colors_named <- setNames(cb_palette_16[1:length(subpops)], subpops)

# Optional overrides
pt_colors_named["HPSW"] <- "#000000"
pt_colors_named["HPCW"] <- "#EE7733"

# Create boxplot with jittered points using custom colors
kinship_plot_subpop <- ggplot(kinship_within_subpop, aes(x = Subpop, y = kinship, color = Subpop)) +
  geom_boxplot(fill = "grey80", color = "black", outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.6, size = 1.5) +
  scale_color_manual(values = pt_colors_named) +
  theme_minimal() +
  labs(title = "Kinship Distribution by Subpopulation",
       x = "Subpopulation",
       y = "Kinship Coefficient") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")

# Save plot
plot_subpop_path <- file.path(outdir, paste0(analysis_name, "_mean_kinship_by_subpop.png"))
ggsave(plot_subpop_path, kinship_plot_subpop, width = 8, height = 5)


# Create grouped labels
kinship_grouped <- kinship_within_subpop %>%
  mutate(group = case_when(
    str_starts(Subpop, "HP") ~ "HP Group",
    str_starts(Subpop, "DD") ~ "DD Group",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(group))

# Summarise mean kinship for each group
kinship_summary_grouped <- kinship_grouped %>%
  group_by(group) %>%
  summarise(mean_kinship = mean(kinship, na.rm = TRUE),
            n_pairs = n()) %>%
  arrange(desc(mean_kinship))

# Save summary table
summary_grouped_csv <- file.path(outdir, "_kinship_summary_HP_DD_combined.csv")
write_csv(kinship_summary_grouped, summary_grouped_csv)

#Summarise relationships in each Subpop

kinship_category_counts <- kinship_within_subpop %>%
  group_by(Subpop, relationship) %>%
  summarise(n_connections = n(), .groups = "drop") %>%
  arrange(Subpop, desc(n_connections))


# Create a table: Subpop as rows, relationship categories as columns
kinship_category_matrix <- kinship_category_counts %>%
  pivot_wider(names_from = relationship, values_from = n_connections, values_fill = 0)

# Save the table
matrix_csv <- file.path(outdir, "_kinship_category_matrix_by_subpop.csv")
write_csv(kinship_category_matrix, matrix_csv)



# Set Subpop as row names and remove it from columns
heatmap_matrix <- kinship_category_matrix %>%
  column_to_rownames("Subpop") %>%
  as.matrix()

### Step 1: Create Kinship Category Count Table ###
kinship_category_counts <- kinship_within_subpop %>%
  group_by(Subpop, relationship) %>%
  summarise(n_connections = n(), .groups = "drop") %>%
  arrange(Subpop, desc(n_connections))

# Save raw summary table
category_counts_csv <- file.path(outdir, "_kinship_category_counts_by_subpop.csv")
write_csv(kinship_category_counts, category_counts_csv)

### Step 2: Create Stacked Bar Plot ###
kinship_barplot <- ggplot(kinship_category_counts, aes(x = Subpop, y = n_connections, fill = relationship)) +
  geom_bar(stat = "identity") +
  labs(title = "Kinship Relationship Composition by Subpop",
       x = "Subpopulation",
       y = "Number of Kinship Connections",
       fill = "Kinship Category") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "right")

# Save plot to file
barplot_path <- file.path(outdir, "_stacked_barplot_kinship_by_subpop.png")
ggsave(barplot_path, kinship_barplot, width = 10, height = 6)

#### Test for significance of difference in mean kinship ########

# Run pairwise Wilcoxon test
wilcox_results <- pairwise.wilcox.test(
  x = kinship_within_subpop$kinship,
  g = kinship_within_subpop$Subpop,
  p.adjust.method = "BH"  # Benjamini-Hochberg correction
)

# Convert matrix to tidy data frame
wilcox_df <- as.data.frame(as.table(wilcox_results$p.value)) %>%
  rename(Subpop1 = Var1, Subpop2 = Var2, p_value = Freq) %>%
  filter(!is.na(p_value)) %>%
  arrange(p_value)

# Save to CSV
wilcox_csv_path <- file.path(outdir, "_pairwise_wilcoxon_kinship.csv")
write_csv(wilcox_df, wilcox_csv_path)

###########################
# Kinship summary data and plot for HP only
###########################
library(SNPRelate)

try(snpgdsClose(genofile), silent = TRUE)

gdsfile_HP <- file.path(outdir, gdsname_HP)

if (file.exists(gdsfile_HP)) {
  message("Existing GDS file found. Removing...")
  file.remove(gdsfile_HP)
}

# Define output GDS file name and path
gdsname_HP <- paste0(analysis_name, "_HP.gds")
gdsfile_HP <- file.path(outdir, gdsname_HP)

# Convert genlight object to GDS format
gl2gds(Progal_HP, outpath = outdir, outfile = gdsname_HP)

# Open the GDS file
genofile_HP <- snpgdsOpen(gdsfile_HP)

# Extract sample and SNP IDs
sample.id_HP <- read.gdsn(index.gdsn(genofile_HP, "sample.id"))
snp.id_HP <- read.gdsn(index.gdsn(genofile_HP, "snp.id"))

# Estimate IBD coefficients using maximum likelihood
ibd_HP <- snpgdsIBDMLE(genofile_HP,
                       sample.id = sample.id_HP,
                       snp.id = snp.id_HP,
                       maf = 0.05,
                       missing.rate = 0.05,
                       num.thread = 2,
                       autosome.only = FALSE)

# Save IBD results
saveRDS(ibd_HP, file = file.path("temp", paste0(analysis_name, "_HP_filtered_ibd.rds.gz")),
        compress = "gzip")

# Extract kinship coefficients
ibd.coeff_HP <- snpgdsIBDSelection(ibd_HP)

# Save kinship coefficients to CSV
write.csv(ibd.coeff_HP, file.path(outdir, paste0(analysis_name, "_HP_filtered_ibd.csv")))

# Convert to symmetric kinship matrix
kinship_mat_HP <- matrix(NA, nrow = length(sample.id_HP), ncol = length(sample.id_HP))
rownames(kinship_mat_HP) <- colnames(kinship_mat_HP) <- sample.id_HP

for (i in 1:nrow(ibd.coeff_HP)) {
  id1 <- ibd.coeff_HP$ID1[i]
  id2 <- ibd.coeff_HP$ID2[i]
  kin <- ibd.coeff_HP$kinship[i]
  kinship_mat_HP[id1, id2] <- kin
  kinship_mat_HP[id2, id1] <- kin
}

# Optional: replace NA with 0 if needed
kinship_mat_HP[is.na(kinship_mat_HP)] <- 0

# Create Subpop lookup table
subpop_df_HP <- data.frame(ID = indNames(Progal_HP),
                           Subpop = Progal_HP@other$ind.metrics$Subpop)

# Add Subpop info to both individuals in ibd.coeff_HP
kinship_subpop_HP <- ibd.coeff_HP %>%
  left_join(subpop_df_HP, by = c("ID1" = "ID")) %>%
  rename(Subpop1 = Subpop) %>%
  left_join(subpop_df_HP, by = c("ID2" = "ID")) %>%
  rename(Subpop2 = Subpop)

# Now filter for within-subpopulation pairs
kinship_within_subpop_HP <- kinship_subpop_HP %>%
  filter(Subpop1 == Subpop2) %>%
  mutate(Subpop = Subpop1)


# Add relationship category based on kinship coefficient
kinship_within_subpop_HP <- kinship_within_subpop_HP %>%
  mutate(relationship = case_when(
    kinship >= 0.45 ~ "Duplicate/Clonal",
    kinship >= 0.375 ~ "Parent-Offspring",
    kinship >= 0.25 ~ "Full Siblings",
    kinship >= 0.125 ~ "Half Siblings",
    kinship >= 0.0625 ~ "Cousins",
    kinship >= 0.03125 ~ "First Cousins once removed",
    kinship >= 0.015625 ~ "Second Cousins",
    TRUE ~ "Distant / weak kinship"
  ))

# Calculate mean kinship per Subpop
kinship_summary_subpop_HP <- kinship_within_subpop_HP %>%
  group_by(Subpop) %>%
  summarise(mean_kinship = mean(kinship, na.rm = TRUE),
            n_pairs = n()) %>%
  arrange(desc(mean_kinship)) %>%
  mutate(Subpop_label = paste0(Subpop, " (", n_pairs, ")"))

# Save summary table
summary_subpop_csv_HP <- file.path(outdir, paste0(analysis_name, "_HP_kinship_summary_by_subpop.csv"))
write_csv(kinship_summary_subpop_HP, summary_subpop_csv_HP)


# Summarise relationships in each Subpop
kinship_category_counts_HP <- kinship_within_subpop_HP %>%
  group_by(Subpop, relationship) %>%
  summarise(n_connections = n(), .groups = "drop") %>%
  arrange(Subpop, desc(n_connections))

# Create a table: Subpop as rows, relationship categories as columns
kinship_category_matrix_HP <- kinship_category_counts_HP %>%
  pivot_wider(names_from = relationship, values_from = n_connections, values_fill = 0)

# Save the table
matrix_csv_HP <- file.path(outdir, paste0(analysis_name, "_HP_kinship_category_matrix_by_subpop.csv"))
write_csv(kinship_category_matrix_HP, matrix_csv_HP)

# Set Subpop as row names and remove it from columns
heatmap_matrix_HP <- kinship_category_matrix_HP %>%
  column_to_rownames("Subpop") %>%
  as.matrix()

# Save raw summary table
category_counts_csv_HP <- file.path(outdir, paste0(analysis_name, "_HP_kinship_category_counts_by_subpop.csv"))
write_csv(kinship_category_counts_HP, category_counts_csv_HP)

###############################
# Run pairwise Wilcoxon test
##########################
# Prepare kinship distributions per subpopulation
kinship_by_subpop <- kinship_within_subpop_HP %>%
  mutate(Subpop = as.character(Subpop)) %>%
  group_by(Subpop) %>%
  summarise(kinship_values = list(kinship), .groups = "drop")

# Generate all pairwise combinations
subpop_pairs <- combn(kinship_by_subpop$Subpop, 2, simplify = FALSE)

# Perform pairwise comparisons
pairwise_comparisons <- lapply(subpop_pairs, function(pair) {
  kin1 <- kinship_by_subpop$kinship_values[kinship_by_subpop$Subpop == pair[1]][[1]]
  kin2 <- kinship_by_subpop$kinship_values[kinship_by_subpop$Subpop == pair[2]][[1]]

  # Use Wilcoxon if sample sizes are equal, otherwise Mann–Whitney U
  test_result <- if (length(kin1) == length(kin2)) {
    wilcox.test(kin1, kin2)
  } else {
    wilcox.test(kin1, kin2, exact = FALSE)
  }

  tibble(
    Subpop1 = pair[1],
    Subpop2 = pair[2],
    p_value = test_result$p.value,
    mean_kinship1 = mean(kin1, na.rm = TRUE),
    mean_kinship2 = mean(kin2, na.rm = TRUE),
    mean_difference = mean(kin1, na.rm = TRUE) - mean(kin2, na.rm = TRUE)
  )
})

# Combine results into a single data frame
pairwise_kinship_stats <- bind_rows(pairwise_comparisons)

# Save to CSV
pairwise_stats_csv_HP <- file.path(outdir, paste0(analysis_name, "_HP_pairwise_kinship_comparison.csv"))
write_csv(pairwise_kinship_stats, pairwise_stats_csv_HP)

library(ggplot2)

# Apply the same color palette for HP subpopulations
kinship_plot_subpop_HP <- ggplot(kinship_within_subpop_HP, aes(x = Subpop, y = kinship, color = Subpop)) +
  geom_boxplot(fill = "grey80", color = "black", outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.6, size = 1.5) +
  scale_color_manual(values = pt_colors_named) +
  theme_minimal() +
  labs(title = "Kinship Distribution by Subpopulation (HP)",
       x = "Subpopulation",
       y = "Kinship Coefficient") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")

# Save the plot
ggsave(filename = file.path(outdir, paste0(analysis_name, "_HP_kinship_boxplot_by_subpop.png")),
       plot = kinship_plot_subpop_HP, width = 8, height = 6)

#################################
# Export kinship edges and nodes for HP only as shapefiles
########################################

# Load Required Libraries
library(sf)
library(dplyr)
library(readr)

### Validate objects ###
if (!exists("Progal_HP")) stop("Progal_HP object not found.")
if (!exists("kinship_subpop_HP")) stop("kinship_subpop_HP object not found.")

### Load Kinship Data ###
kinship_data_HP <- kinship_subpop_HP
required_cols <- c("ID1", "ID2", "kinship", "Subpop1", "Subpop2")
if (!all(required_cols %in% colnames(kinship_data_HP))) {
  stop("kinship_subpop_HP must contain columns: ID1, ID2, kinship, Subpop1, Subpop2")
}

### Load Individual Geographic Data ###
geo_data_HP <- data.frame(
  ID = as.character(Progal_HP@other$ind.metrics$id),
  X = Progal_HP@other$latlon$lon,
  Y = Progal_HP@other$latlon$lat
)

### Remove Missing Values ###
geo_data_HP <- geo_data_HP %>% drop_na(X, Y)
kinship_data_HP <- kinship_data_HP %>% drop_na(ID1, ID2)

### Warn if IDs in kinship_data_HP do not match geo_data_HP ###
missing_ids <- setdiff(c(kinship_data_HP$ID1, kinship_data_HP$ID2), geo_data_HP$ID)
if (length(missing_ids) > 0) {
  warning(paste("The following IDs in kinship data have no matching coordinates:", paste(missing_ids, collapse = ", ")))
}

### Assign Kinship Relationship Categories ###
kinship_data_HP <- kinship_data_HP %>%
  mutate(relationship = case_when(
    kinship >= 0.48 ~ "Clone / Identical Twin",
    kinship >= 0.25 ~ "Full Siblings / Parent-Child",
    kinship >= 0.125 ~ "Half-Siblings / Grandparent-Grandchild",
    kinship >= 0.0625 ~ "First Cousins",
    kinship >= 0.03125 ~ "First Cousins once removed",
    kinship >= 0.015625 ~ "Second Cousins",
    TRUE ~ "Distant / Weak Kinship"
  ))

### Create Node Data ###
nodes_HP <- geo_data_HP %>%
  st_as_sf(coords = c("X", "Y"), crs = 4326)

### Create Edge Data ###
edges_HP <- kinship_data_HP %>%
  rowwise() %>%
  mutate(geometry = st_sfc(st_linestring(
    matrix(c(geo_data_HP$X[match(ID1, geo_data_HP$ID)], geo_data_HP$Y[match(ID1, geo_data_HP$ID)],
             geo_data_HP$X[match(ID2, geo_data_HP$ID)], geo_data_HP$Y[match(ID2, geo_data_HP$ID)]),
           ncol = 2, byrow = TRUE)
  ), crs = 4326)) %>%
  ungroup() %>%
  select(ID1, ID2, kinship, Subpop1, Subpop2, relationship, geometry) %>%
  st_as_sf()

### Ensure CRS Consistency ###
st_crs(nodes_HP) <- 4326
st_crs(edges_HP) <- 4326

### Create output directory if missing ###
if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

### Define output paths ###
nodes_shp_HP <- file.path(outdir, "_kinship_nodes_HP.shp")
nodes_csv_HP <- file.path(outdir, "_kinship_nodes_HP.csv")
edges_shp_HP <- file.path(outdir, "_kinship_edges_HP.shp")
edges_csv_HP <- file.path(outdir, "_kinship_edges_HP.csv")
edges_geojson_HP <- file.path(outdir, "_kinship_network_HP.geojson")
summary_csv_HP <- file.path(outdir, "_relationship_summary_HP.csv")

### Write files ###
st_write(nodes_HP, nodes_shp_HP, delete_layer = TRUE)
write_csv(nodes_HP, nodes_csv_HP)

st_write(edges_HP, edges_shp_HP, delete_layer = TRUE)
write_csv(edges_HP, edges_csv_HP)

### Clean up GeoJSON export ###
edges_clean_HP <- edges_HP %>%
  mutate(across(where(is.factor), as.character)) %>%
  st_as_sf()

st_write(edges_clean_HP, edges_geojson_HP)

### Create and save summary table ###
relationship_summary_HP <- kinship_data_HP %>%
  count(relationship, name = "count") %>%
  arrange(desc(count))

write_csv(relationship_summary_HP, summary_csv_HP)

### Log summary ###
message(paste("Export complete:",
              nrow(nodes_HP), "nodes and",
              nrow(edges_HP), "edges processed."))


#############################################
# Kinship summary data and plot for DD only
#############################################
library(SNPRelate)

# Define output GDS file name and path
gdsname_DD <- paste0(analysis_name, "_DD.gds")
gdsfile_DD <- file.path(outdir, gdsname_DD)

# Convert genlight object to GDS format
gl2gds(Progal_DD, outpath = outdir, outfile = gdsname_DD)

# Open the GDS file
genofile_DD <- snpgdsOpen(gdsfile_DD)

# Extract sample and SNP IDs
sample.id_DD <- read.gdsn(index.gdsn(genofile_DD, "sample.id"))
snp.id_DD <- read.gdsn(index.gdsn(genofile_DD, "snp.id"))

# Estimate IBD coefficients using maximum likelihood
ibd_DD <- snpgdsIBDMLE(genofile_DD,
                       sample.id = sample.id_DD,
                       snp.id = snp.id_DD,
                       maf = 0.05,
                       missing.rate = 0.05,
                       num.thread = 2,
                       autosome.only = FALSE)

# Save IBD results
saveRDS(ibd_DD, file = file.path("temp", paste0(analysis_name, "_DD_filtered_ibd.rds.gz")),
        compress = "gzip")

# Extract kinship coefficients
ibd.coeff_DD <- snpgdsIBDSelection(ibd_DD)

# Save kinship coefficients to CSV
write.csv(ibd.coeff_DD, file.path(outdir, paste0(analysis_name, "_DD_filtered_ibd.csv")))

# Convert to symmetric kinship matrix
kinship_mat_DD <- matrix(NA, nrow = length(sample.id_DD), ncol = length(sample.id_DD))
rownames(kinship_mat_DD) <- colnames(kinship_mat_DD) <- sample.id_DD

for (i in 1:nrow(ibd.coeff_DD)) {
  id1 <- ibd.coeff_DD$ID1[i]
  id2 <- ibd.coeff_DD$ID2[i]
  kin <- ibd.coeff_DD$kinship[i]
  kinship_mat_DD[id1, id2] <- kin
  kinship_mat_DD[id2, id1] <- kin
}

# Optional: replace NA with 0 if needed
kinship_mat_DD[is.na(kinship_mat_DD)] <- 0

# Create Subpop lookup table
subpop_df_DD <- data.frame(ID = indNames(Progal_DD),
                           Subpop = Progal_DD@other$ind.metrics$Subpop)

# Add Subpop info to both individuals in ibd.coeff_DD
kinship_subpop_DD <- ibd.coeff_DD %>%
  left_join(subpop_df_DD, by = c("ID1" = "ID")) %>%
  rename(Subpop1 = Subpop) %>%
  left_join(subpop_df_DD, by = c("ID2" = "ID")) %>%
  rename(Subpop2 = Subpop)

# Now filter for within-subpopulation pairs
kinship_within_subpop_DD <- kinship_subpop_DD %>%
  filter(Subpop1 == Subpop2) %>%
  mutate(Subpop = Subpop1)

# Add relationship category based on kinship coefficient
kinship_within_subpop_DD <- kinship_within_subpop_DD %>%
  mutate(relationship = case_when(
    kinship >= 0.45 ~ "Duplicate/Clonal",
    kinship >= 0.375 ~ "Parent-Offspring",
    kinship >= 0.25 ~ "Full Siblings",
    kinship >= 0.125 ~ "Half Siblings",
    kinship >= 0.0625 ~ "Cousins",
    kinship >= 0.03125 ~ "First Cousins once removed",
    kinship >= 0.015625 ~ "Second Cousins",
    TRUE ~ "Distant / weak kinship"
  ))

# Calculate mean kinship per Subpop
kinship_summary_subpop_DD <- kinship_within_subpop_DD %>%
  group_by(Subpop) %>%
  summarise(mean_kinship = mean(kinship, na.rm = TRUE),
            n_pairs = n()) %>%
  arrange(desc(mean_kinship)) %>%
  mutate(Subpop_label = paste0(Subpop, " (", n_pairs, ")"))

# Save summary table
summary_subpop_csv_DD <- file.path(outdir, paste0(analysis_name, "_DD_kinship_summary_by_subpop.csv"))
write_csv(kinship_summary_subpop_DD, summary_subpop_csv_DD)

# Summarise relationships in each Subpop
kinship_category_counts_DD <- kinship_within_subpop_DD %>%
  group_by(Subpop, relationship) %>%
  summarise(n_connections = n(), .groups = "drop") %>%
  arrange(Subpop, desc(n_connections))

# Create a table: Subpop as rows, relationship categories as columns
kinship_category_matrix_DD <- kinship_category_counts_DD %>%
  pivot_wider(names_from = relationship, values_from = n_connections, values_fill = 0)

# Save the table
matrix_csv_DD <- file.path(outdir, paste0(analysis_name, "_DD_kinship_category_matrix_by_subpop.csv"))
write_csv(kinship_category_matrix_DD, matrix_csv_DD)

# Set Subpop as row names and remove it from columns
heatmap_matrix_DD <- kinship_category_matrix_DD %>%
  column_to_rownames("Subpop") %>%
  as.matrix()

# Save raw summary table
category_counts_csv_DD <- file.path(outdir, paste0(analysis_name, "_DD_kinship_category_counts_by_subpop.csv"))
write_csv(kinship_category_counts_DD, category_counts_csv_DD)

####################
# Run pairwise Wilcoxon test
####################
kinship_by_subpop <- kinship_within_subpop_DD %>%
  mutate(Subpop = as.character(Subpop)) %>%
  group_by(Subpop) %>%
  summarise(kinship_values = list(kinship), .groups = "drop")

subpop_pairs <- combn(kinship_by_subpop$Subpop, 2, simplify = FALSE)

pairwise_comparisons <- lapply(subpop_pairs, function(pair) {
  kin1 <- kinship_by_subpop$kinship_values[kinship_by_subpop$Subpop == pair[1]][[1]]
  kin2 <- kinship_by_subpop$kinship_values[kinship_by_subpop$Subpop == pair[2]][[1]]

  test_result <- if (length(kin1) == length(kin2)) {
    wilcox.test(kin1, kin2)
  } else {
    wilcox.test(kin1, kin2, exact = FALSE)
  }

  tibble(
    Subpop1 = pair[1],
    Subpop2 = pair[2],
    p_value = test_result$p.value,
    mean_kinship1 = mean(kin1, na.rm = TRUE),
    mean_kinship2 = mean(kin2, na.rm = TRUE),
    mean_difference = mean(kin1, na.rm = TRUE) - mean(kin2, na.rm = TRUE)
  )
})

pairwise_kinship_stats <- bind_rows(pairwise_comparisons)

pairwise_stats_csv_DD <- file.path(outdir, paste0(analysis_name, "_DD_pairwise_kinship_comparison.csv"))
write_csv(pairwise_kinship_stats, pairwise_stats_csv_DD)

# Boxplot of kinship distributions
library(ggplot2)

# Apply the same color palette for DD subpopulations
kinship_plot_subpop_DD <- ggplot(kinship_within_subpop_DD, aes(x = Subpop, y = kinship, color = Subpop)) +
  geom_boxplot(fill = "grey80", color = "black", outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.6, size = 1.5) +
  scale_color_manual(values = pt_colors_named) +
  theme_minimal() +
  labs(title = "Kinship Distribution by Subpopulation (DD)",
       x = "Subpopulation",
       y = "Kinship Coefficient") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")

# Save the plot
ggsave(filename = file.path(outdir, paste0(analysis_name, "_DD_kinship_boxplot_by_subpop.png")),
       plot = kinship_plot_subpop_DD, width = 8, height = 6)
####################################################
# Export kinship edges and nodes for DD only
######################################################

# Load Required Libraries
library(sf)
library(dplyr)
library(readr)

### Validate objects ###
if (!exists("Progal_DD")) stop("Progal_DD object not found.")
if (!exists("kinship_subpop_DD")) stop("kinship_subpop_DD object not found.")

### Load Kinship Data ###
kinship_data_DD <- kinship_subpop_DD
required_cols <- c("ID1", "ID2", "kinship", "Subpop1", "Subpop2")
if (!all(required_cols %in% colnames(kinship_data_DD))) {
  stop("kinship_subpop_DD must contain columns: ID1, ID2, kinship, Subpop1, Subpop2")
}

### Load Individual Geographic Data ###
geo_data_DD <- data.frame(
  ID = as.character(Progal_DD@other$ind.metrics$id),
  X = Progal_DD@other$latlon$lon,
  Y = Progal_DD@other$latlon$lat
)

### Remove Missing Values ###
geo_data_DD <- geo_data_DD %>% drop_na(X, Y)
kinship_data_DD <- kinship_data_DD %>% drop_na(ID1, ID2)

### Warn if IDs in kinship_data_DD do not match geo_data_DD ###
missing_ids <- setdiff(c(kinship_data_DD$ID1, kinship_data_DD$ID2), geo_data_DD$ID)
if (length(missing_ids) > 0) {
  warning(paste("The following IDs in kinship data have no matching coordinates:", paste(missing_ids, collapse = ", ")))
}

### Assign Kinship Relationship Categories ###
kinship_data_DD <- kinship_data_DD %>%
  mutate(relationship = case_when(
    kinship >= 0.48 ~ "Clone / Identical Twin",
    kinship >= 0.25 ~ "Full Siblings / Parent-Child",
    kinship >= 0.125 ~ "Half-Siblings / Grandparent-Grandchild",
    kinship >= 0.0625 ~ "First Cousins",
    kinship >= 0.03125 ~ "First Cousins once removed",
    kinship >= 0.015625 ~ "Second Cousins",
    TRUE ~ "Distant / Weak Kinship"
  ))

### Create Node Data ###
nodes_DD <- geo_data_DD %>%
  st_as_sf(coords = c("X", "Y"), crs = 4326)

### Create Edge Data ###
edges_DD <- kinship_data_DD %>%
  rowwise() %>%
  mutate(geometry = st_sfc(st_linestring(
    matrix(c(geo_data_DD$X[match(ID1, geo_data_DD$ID)], geo_data_DD$Y[match(ID1, geo_data_DD$ID)],
             geo_data_DD$X[match(ID2, geo_data_DD$ID)], geo_data_DD$Y[match(ID2, geo_data_DD$ID)]),
           ncol = 2, byrow = TRUE)
  ), crs = 4326)) %>%
  ungroup() %>%
  select(ID1, ID2, kinship, Subpop1, Subpop2, relationship, geometry) %>%
  st_as_sf()

### Ensure CRS Consistency ###
st_crs(nodes_DD) <- 4326
st_crs(edges_DD) <- 4326

### Create output directory if missing ###
if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

### Define output paths ###
nodes_shp_DD <- file.path(outdir, "_kinship_nodes_DD.shp")
nodes_csv_DD <- file.path(outdir, "_kinship_nodes_DD.csv")
edges_shp_DD <- file.path(outdir, "_kinship_edges_DD.shp")
edges_csv_DD <- file.path(outdir, "_kinship_edges_DD.csv")
edges_geojson_DD <- file.path(outdir, "_kinship_network_DD.geojson")
summary_csv_DD <- file.path(outdir, "_relationship_summary_DD.csv")

### Write files ###
st_write(nodes_DD, nodes_shp_DD, delete_layer = TRUE)
write_csv(nodes_DD, nodes_csv_DD)

st_write(edges_DD, edges_shp_DD, delete_layer = TRUE)
write_csv(edges_DD, edges_csv_DD)

### Clean up GeoJSON export ###
edges_clean_DD <- edges_DD %>%
  mutate(across(where(is.factor), as.character)) %>%
  st_as_sf()

st_write(edges_clean_DD, edges_geojson_DD)

### Create and save summary table ###
relationship_summary_DD <- kinship_data_DD %>%
  count(relationship, name = "count") %>%
  arrange(desc(count))

write_csv(relationship_summary_DD, summary_csv_DD)

### Log summary ###
message(paste("Export complete:",
              nrow(nodes_DD), "nodes and",
              nrow(edges_DD), "edges processed."))

######################################################################
# Mean kinship between HP & DD
######################################################################

# Add Subpop info to geo_data
geo_data <- geo_data %>%
  mutate(Subpop = Progal_gl4@other$ind.metrics$Subpop)

# Merge Subpop info into kinship_data for both individuals
kinship_subpop <- kinship_data %>%
  left_join(geo_data %>% select(ID, Subpop), by = c("ID1" = "ID")) %>%
  rename(Subpop1 = Subpop) %>%
  left_join(geo_data %>% select(ID, Subpop), by = c("ID2" = "ID")) %>%
  rename(Subpop2 = Subpop)

# Filter for within-subpopulation kinship pairs
kinship_within_subpop <- kinship_subpop %>%
  filter(Subpop1 == Subpop2) %>%
  mutate(Subpop = Subpop1)

# Calculate mean kinship per Subpop
kinship_summary_subpop <- kinship_within_subpop %>%
  group_by(Subpop) %>%
  summarise(mean_kinship = mean(kinship, na.rm = TRUE),
            n_pairs = n()) %>%
  arrange(desc(mean_kinship)) %>%
  mutate(Subpop_label = paste0(Subpop, " (", n_pairs, ")"))

# Save summary table
summary_subpop_csv <- file.path(outdir, "_kinship_summary_by_subpop.csv")
write_csv(kinship_summary_subpop, summary_subpop_csv)



#############################################################################
## Setup
######################################################################
## Install packages - commented out because they only need to be installed once.
#     The first time you run this script, select the first command
#     and click the "Run" button above. Repeat with other lines.

# install.packages("PopGenReport",dep=T)
# install.packages("vegan",dep=T)
# install.packages("readxl")

## After installing the packages, comment out the lines above to avoid
#     unnecessarily reinstalling them.


## Load spatial autocorrelation function - may need to add file path
#source(indir,"spautocor2_function.r")

spautocor2=function (gen.m, eucl.m, shuffle = FALSE, bins = 10)
{
  gd <- gen.m
  ed <- eucl.m
  if (shuffle == TRUE) {
    gdd <- as.dist(gd)
    gdsample <- sample(1:length(gdd), length(gdd))
    gd[lower.tri(gd)] <- gdd[gdsample]
    gd[upper.tri(gd)] <- gdd[gdsample]
    diag(gd) <- 0
  }
  cdmat <- function(gd) {
    dimen <- nrow(gd)
    sgd <- sum(gd, na.rm = TRUE)
    cscd <- matrix(colSums(gd, na.rm = TRUE), dimen, dimen)
    rscd <- matrix(rowSums(gd, na.rm = TRUE), dimen, dimen,
                   byrow = TRUE)
    cd <- 0.5 * (-gd + 1/dimen * (cscd + rscd) - 1/dimen^2 *
                   (sgd))
    cd
  }
  cd <- cdmat(gd)
  ed[upper.tri(ed)] <- NA
  diag(ed) <- NA
  r <- NA
  distance <- NA
  N <- NA
  steps <- signif(diff(range(ed, na.rm = TRUE))/bins, 4)
  # for (d in 0:bins) {
  for (i in 1:(bins+1)) {
    d=i-1
    if(d==0) index=which(ed==0,arr.ind = T)
    else index <- which(ed <= (d) * steps & ed > (d-1) * steps,
                        arr.ind = TRUE)
    cx <- sum(cd[index])
    cxii <- sum(diag(cd)[index[, 1]])
    cxjj <- sum(diag(cd)[index[, 2]])
    r[i] <- 2 * cx/(cxii + cxjj)
    distance[i] <- steps * (d)
    N[i] <- length(index)
  }
  if (shuffle == FALSE)
    res <- data.frame(bin = distance, N = N, r = r)
  else res <- data.frame(r = r)
  res
}

## Check working directory
getwd()



## Set the working directory - you will need to change the file path to
#     suit your system
#setwd("C:/Users/shann/OneDrive - University of New England/Bachelor of Science Honours/Analyses/Templates and Examples/Spatial autocorrelation")

# genlight to genalex coversion
gl2genalex(
  Progal_HP,
  outfile = "genalex_HP.csv",
  outpath = outdir,
  overwrite = FALSE,
  verbose = NULL
)

######################################################################
## Load and inspect data
######################################################################

##################################################################
## Create distance matrices
##################################################################

# Convert genlight to genind
genind_HP <- gl2gi(Progal_HP)

# Check the result
genind_HP

## Genetic distance matrix (following Smouse and Peakall 1999)
Dgen=gd.smouse(genind_HP)
nInd(genind_HP)
indNames(genind_HP)
length(unique(indNames(genind_HP)))
dim(genind_HP$other$ind.metrics)
indNames(genind_HP)[!indNames(genind_HP) %in% names(Dgen)]

## Geographic distance matrix containing Euclidean distances
Dgeo=dist(Progal_HP$other$xy,method="euclidean")

## Compare sizes
str(Dgen)
str(Dgeo)

##################################################################
## Mantel test
##################################################################
## Plot genetic vs geographic distances
ggplot(data.frame(Dgeo=c(Dgeo),Dgen=c(Dgen)),aes(Dgeo,Dgen))+
  geom_point()+
  stat_smooth()
ggsave(file.path(outdir,paste(analysis_name,"gen vs. geo dist.pdf",sep=".")))

## zoom in on the smoothed curve
ggplot(data.frame(Dgeo=c(Dgeo),Dgen=c(Dgen)),aes(Dgeo,Dgen))+
  # geom_point()+
  stat_smooth()
ggsave(file.path(outdir,paste(analysis_name,"gen vs. geo smoothed.pdf",sep=".")))

######################################
## Mantel tests
#######################################
## untransformed data
IBD <- mantel(xdis = Dgeo, ydis = Dgen, method = "pearson")
IBD

## log-transform geographic distance
IBD_logDgeo <- mantel(xdis = log(Dgeo + 1), ydis = Dgen, method = "pearson")
IBD_logDgeo

## Spearman's rank-correlation
IBD_spearman <- mantel(xdis = Dgeo, ydis = Dgen, method = "spearman")
IBD_spearman

## Save results to outdir
writeLines(c(
  "Mantel Test Results",
  "====================",
  "",
  "Untransformed (Pearson):",
  capture.output(IBD),
  "",
  "Log-transformed Geographic Distance (Pearson):",
  capture.output(IBD_logDgeo),
  "",
  "Spearman's Rank Correlation:",
  capture.output(IBD_spearman)
), con = file.path(outdir, paste0(analysis_name, "_mantel_results.txt")))


# Data frame
dist_df <- data.frame(Dgeo = as.numeric(Dgeo), Dgen = as.numeric(Dgen))

# Final plot
p_final <- ggplot(dist_df, aes(x = Dgeo, y = Dgen)) +

  # Heatmap with high resolution and full opacity
  stat_density_2d(
    aes(fill = after_stat(density)),
    geom = "tile",         # ⬅️ Use tile instead of raster
    contour = FALSE,
    alpha = 1,
    n = 500,
    show.legend = TRUE
  ) +

  # Strong color ramp: cool → warm → hot
  scale_fill_gradientn(
    colours = c("#FFFFFF", "#08306B", "#08519C", "#3182BD", "#6BAED6", "#FFFFB2", "#FD8D3C", "#E31A1C"),
    name = "Point Density\n(pairs per unit area)",
    breaks = c(0.0001, 0.001, 0.01, 0.1),
    labels = c("Very Low", "Low", "Medium", "High")
  ) +

  # Points on top, 85% transparent
  geom_point(size = 0.01, color = "grey", alpha = 0.15) +

  # Trend line
  geom_smooth(method = "loess", color = "white", linewidth = 2, se = FALSE) +

  # White background and spacing fixes
  theme_minimal(base_size = 14) +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    panel.grid = element_blank(),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10),
    plot.title.position = "plot",
    plot.title = element_text(margin = margin(b = 20)),
    plot.margin = margin(t = 40, r = 40, b = 30, l = 40)  # Generous margins
  ) +

  labs(
    title = "Genetic vs Geographic Distance",
    x = "Geographic Distance (m)",
    y = "Genetic Distance (Euclidean)"
  ) +

  guides(fill = guide_colorbar(title.position = "top")) +
  coord_cartesian(ylim = c(70, 80), clip = "on")  # Clip ON to respect margins

# Display
plot(p_final)

# Save high-quality plot
ggsave(file.path(outdir, paste0(analysis_name, ".gen_vs_geo_final_heatmap.png")),
       plot = p_final, width = 10, height = 7, dpi = 300)



# Progal_HP$other$ind.metrics$site=factor(substr(pop(Progal_HP),1,2))
#
# Progal_HP=Progal_gl4 [Progal_gl4$other$ind.metrics$site=="HP",]


##################################################################
## Spatial autocorrelation analysis
##################################################################

saa_with_output <- function(gen.d, eucl.d, reps = 100, nbins = 10, outdir, analysis_name) {
  gen.m <- as.matrix(gen.d)
  eucl.m <- as.matrix(eucl.d)

  # Observed spatial autocorrelation
  splist <- spautocor2(gen.m, eucl.m, shuffle = FALSE, bins = nbins)

  # Null model permutations
  bssplist <- replicate(reps, spautocor2(gen.m, eucl.m, shuffle = TRUE, bins = nbins))

  # Convert permutation output into matrix
  bs <- matrix(unlist(bssplist), nrow = reps, ncol = nbins + 1, byrow = TRUE)
  bs.l <- apply(bs, 2, quantile, probs = 0.025, na.rm = TRUE)
  bs.u <- apply(bs, 2, quantile, probs = 0.975, na.rm = TRUE)

  # Combine observed and CI bounds
  splist <- cbind(splist, r.l = bs.l, r.u = bs.u)

  # Add interpretation column
  interpretation <- ifelse(splist$r > splist$r.u, "Significant positive autocorrelation",
                           ifelse(splist$r < splist$r.l, "Significant negative autocorrelation",
                                  "Not significant"))

  splist <- cbind(splist, interpretation)

  # Save as CSV
  out_file <- file.path(outdir, paste0(analysis_name, "_SAA_", nbins, "bins_results.csv"))
  write.csv(splist, out_file, row.names = FALSE)

  # ---- Polished Plot with CI Fill ----
  plot_file <- file.path(outdir, paste0(analysis_name, "_SAA_", nbins, "bins_plot.pdf"))
  pdf(plot_file, width = 8, height = 6)

  # Set up plot
  plot(1:nrow(splist), splist$r, type = "n",
       ylab = "Spatial Autocorrelation (r)",
       xlab = "Distance Class (endpoint)",
       axes = FALSE)

  # Fill CI area
  polygon(c(1:nrow(splist), rev(1:nrow(splist))),
          c(splist$r.u, rev(splist$r.l)),
          col = adjustcolor("#D95F02", alpha.f = 0.2), border = NA)

  # Add lines
  lines(1:nrow(splist), splist$r, col = "steelblue", lwd = 2)
  lines(1:nrow(splist), splist$r.u, col = "#D95F02", lty = 2)
  lines(1:nrow(splist), splist$r.l, col = "#D95F02", lty = 2)

  # Add points
  points(1:nrow(splist), splist$r, pch = 16, col = "steelblue")

  # Axes and labels
  axis(2, las = 1)
  axis(1, at = 1:nrow(splist), labels = signif(splist$bin, 3))
  axis(1, at = 1:nrow(splist), labels = splist$N, line = 1, tick = FALSE)
  box()
  abline(h = 0, lty = 2, col = "grey50")

  # Legend
  legend("topright",
         legend = c("Observed r", "95% CI"),
         col = c("steelblue", "#D95F02"),
         lty = c(1, 2),
         lwd = c(2, 1),
         bty = "n")

  dev.off()

  return(splist)
}

# Run for 10, 20, and 50 bins
saa10 <- saa_with_output(Dgen, Dgeo, reps = 99, nbins = 10, outdir = outdir, analysis_name = analysis_name)
saa20 <- saa_with_output(Dgen, Dgeo, reps = 99, nbins = 20, outdir = outdir, analysis_name = analysis_name)
saa50 <- saa_with_output(Dgen, Dgeo, reps = 99, nbins = 50, outdir = outdir, analysis_name = analysis_name)

# saaM20=saa(DgenM,DgeoM,reps=99,nbins=20)
# saaM20
# saaF20=saa(DgenF,DgeoF,reps=99,nbins=20)
# saaF20


##################################################################
# Push to github
##################################################################

# ============================================================
# STEP 1: Install and load required packages
# ============================================================
install.packages(c("usethis", "gitcreds"))
library(usethis)
library(gitcreds)

# ============================================================
# STEP 2: Set up GitHub authentication
# ============================================================
# Generate a Personal Access Token (PAT) on GitHub:
#   - Go to: GitHub → Settings → Developer settings → Personal access tokens → Tokens (classic)
#   - Click "Generate new token"
#   - Select "repo" scope (and optionally workflow)
#   - Copy the token
#
# Store the token securely in R:
gitcreds::gitcreds_set()
# When prompted, paste your GitHub PAT and press Enter.
# This step is done ONCE per machine. Your token will be saved for future pushes.

# ============================================================
# STEP 3: Initialize Git in your current project
# ============================================================
# Make sure your working directory is set to the folder containing your script:
# Example:
# setwd("path/to/your/project")
#
# Initialize Git for this project:
usethis::create_project("C:\Users\shann\OneDrive - University of New England\Bachelor of Science Honours\Analyses\Final outputs from cluster 22.11.25\Base_Files")
usethis::use_git()

# ============================================================
# STEP 4: Create a GitHub repository and push initial commit
# ============================================================
# This will:
#   - Create a new GitHub repo under your account
#   - Push your local files to GitHub
# If you want a private repo, set private = TRUE
usethis::use_github(private = FALSE)

# ============================================================
# STEP 5: Commit and push updates whenever you change your script
# ============================================================
# After editing your script, run:
usethis::use_git_commit("Update analysis script")  # Replace message with something meaningful
usethis::use_git_push()
# These two lines are what you run EVERY TIME you want to update GitHub.

# ============================================================
# OPTIONAL: Create a new project and GitHub repo in one go
# ============================================================
# If starting fresh:
# usethis::create_project("path/to/new/project")
# setwd("path/to/new/project")
# usethis::use_git()
# usethis::use_github()
