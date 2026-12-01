#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(dada2))
args <- commandArgs(TRUE)
stopifnot(length(args) == 6)
input <- args[1]; output <- args[2]
trunc <- as.integer(args[3:4]); ee <- as.numeric(args[5:6])
stopifnot(all(trunc > 0), all(is.finite(ee)), all(ee >= 0), !dir.exists(output))
dir.create(output, recursive=TRUE)
writeLines(capture.output(sessionInfo()), file.path(output, "sessionInfo.txt"))
set.seed(42)
samples <- c(paste0("Mock", 1:5), "NegCtrl")
f <- file.path(input, paste0(samples, "_R1.fastq.gz"))
r <- file.path(input, paste0(samples, "_R2.fastq.gz"))
stopifnot(all(file.exists(c(f,r))))
dir.create(file.path(output,"filtered"))
ff <- file.path(output,"filtered",basename(f)); rr <- file.path(output,"filtered",basename(r))
stats <- filterAndTrim(f,ff,r,rr,truncLen=trunc,trimLeft=0,maxEE=ee,
  truncQ=2,maxN=0,minLen=20,rm.phix=FALSE,rm.lowcomplex=0,
  compress=TRUE,multithread=FALSE,matchIDs=TRUE)
track <- data.frame(sample=samples,role=c(rep("sample",5),"control"),
  input_pairs=stats[,1],filtered_pairs=stats[,2],denoised_F=0,denoised_R=0,
  merged_pairs=0,nonchim_pairs=0,asvs=0,row.names=NULL)
write.table(track,file.path(output,"tracking.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
active <- which(stats[,2] > 0)
learn <- intersect(1:5, active)
if (!length(learn)) stop("No mock reads available for learning errors")
errF <- learnErrors(ff[learn],nbases=1e8,multithread=2,randomize=FALSE,verbose=TRUE)
errR <- learnErrors(rr[learn],nbases=1e8,multithread=2,randomize=FALSE,verbose=TRUE)
saveRDS(list(forward=errF,reverse=errR),file.path(output,"error_models.rds"))
dF <- dada(ff[active],err=errF,pool=FALSE,multithread=2,verbose=TRUE)
dR <- dada(rr[active],err=errR,pool=FALSE,multithread=2,verbose=TRUE)
names(dF) <- names(dR) <- samples[active]
merged <- mergePairs(dF,ff[active],dR,rr[active],minOverlap=20,maxMismatch=0,
  trimOverhang=FALSE,verbose=TRUE)
names(merged) <- samples[active]
tab <- makeSequenceTable(merged)
clean <- tab
# Consensus across mocks only; control is evaluated separately so it cannot
# influence mock chimera calls. No contamination subtraction is performed.
mock_rows <- which(rownames(tab) != "NegCtrl")
if(ncol(tab)>0 && length(mock_rows)>0) {
  mock_clean <- removeBimeraDenovo(tab[mock_rows,,drop=FALSE],method="consensus",multithread=2,verbose=TRUE)
  clean[mock_rows,] <- 0
  clean[rownames(mock_clean),colnames(mock_clean)] <- mock_clean
}
if(ncol(tab)>0 && "NegCtrl" %in% rownames(tab)) {
  control_clean <- removeBimeraDenovo(tab["NegCtrl",,drop=FALSE],method="per-sample",multithread=2,verbose=TRUE)
  clean["NegCtrl",] <- 0
  clean[rownames(control_clean),colnames(control_clean)] <- control_clean
}
for(j in seq_along(active)) {
  i <- active[j]; s <- samples[i]
  track$denoised_F[i] <- sum(getUniques(dF[[j]]))
  track$denoised_R[i] <- sum(getUniques(dR[[j]]))
  track$merged_pairs[i] <- sum(merged[[j]]$abundance)
  if(s %in% rownames(clean)) {
    track$nonchim_pairs[i] <- sum(clean[s,])
    track$asvs[i] <- sum(clean[s,]>0)
  }
}
stopifnot(all(track$nonchim_pairs <= track$merged_pairs),
          all(track$merged_pairs <= pmin(track$denoised_F,track$denoised_R)),
          all(track$filtered_pairs <= track$input_pairs))
write.table(track,file.path(output,"tracking.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
saveRDS(list(merged=tab,nonchim=clean),file.path(output,"sequence_tables.rds"))
long <- data.frame(sample=character(),sequence=character(),abundance=numeric())
for(s in rownames(clean)) {
  keep <- which(clean[s,]>0)
  if(length(keep)) long <- rbind(long,data.frame(sample=s,sequence=colnames(clean)[keep],abundance=as.numeric(clean[s,keep])))
}
write.table(long,file.path(output,"asvs_by_sample.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
writeLines("complete",file.path(output,"COMPLETE"))
