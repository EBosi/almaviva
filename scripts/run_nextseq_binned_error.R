#!/usr/bin/env Rscript
# Controlled error-estimator intervention on unchanged filtered inputs.
suppressPackageStartupMessages(library(dada2))
stopifnot(as.character(packageVersion("dada2")) == "1.30.0")
args <- commandArgs(TRUE)
stopifnot(length(args) %in% c(3,4))
input <- args[1]; output <- args[2]; upstream <- args[3]
stopifnot(!dir.exists(output))
# Evaluate only the official function assignment; do not replace other functions.
expressions <- parse(upstream)
selected <- Filter(function(x) is.call(x) && identical(x[[1]],as.name("<-")) &&
                    identical(x[[2]],as.name("makeBinnedQualErrfun")),as.list(expressions))
stopifnot(length(selected)==1)
plugin <- new.env(parent=baseenv())
eval(selected[[1]],envir=plugin)
binned <- plugin$makeBinnedQualErrfun(c(2,12,24,40))
# Validate compatibility on existing transitions before any expensive run.
old <- readRDS(file.path(input,"error_models.rds"))
for(e in old) {
  test <- binned(e$trans)
  stopifnot(identical(dim(test),dim(e$err_out)),all(is.finite(test)),all(test>0),all(test<=1))
  for(i in seq(1,16,4)) stopifnot(max(abs(colSums(test[i:(i+3),])-1))<1e-12)
  for(base in c("A","C","G","T")) for(target in setdiff(c("A","C","G","T"),base)) {
    tr <- paste0(base,"2",target)
    for(q in c("12","24","40")) {
      denom <- sum(e$trans[paste0(base,"2",c("A","C","G","T")),q])
      if(denom>0) stopifnot(abs(test[tr,q]-min(.25,max(1e-7,e$trans[tr,q]/denom)))<1e-12)
    }
  }
}
dir.create(output,recursive=TRUE)
writeLines(capture.output(sessionInfo()),file.path(output,"sessionInfo.txt"))
writeLines(capture.output(binned),file.path(output,"error_estimator.txt"))
set.seed(42)
samples <- c(paste0("Mock",1:5),"NegCtrl")
ff <- file.path(input,"filtered",paste0(samples,"_R1.fastq.gz"))
rr <- file.path(input,"filtered",paste0(samples,"_R2.fastq.gz"))
stopifnot(all(file.exists(c(ff,rr))))
track <- read.delim(file.path(input,"tracking.tsv"),check.names=FALSE)
stopifnot(identical(track$sample,samples))
track[,c("denoised_F","denoised_R","merged_pairs","nonchim_pairs","asvs")] <- 0
active <- which(track$filtered_pairs>0)
learn <- intersect(1:5,active)
learnF <- ff[learn]; learnR <- rr[learn]
if(length(args)==4) {
  learnF <- file.path(args[4],paste0(samples[learn],"_R1.fastq.gz"))
  learnR <- file.path(args[4],paste0(samples[learn],"_R2.fastq.gz"))
  stopifnot(all(file.exists(c(learnF,learnR))))
}
errF <- learnErrors(learnF,nbases=1e8,multithread=2,randomize=FALSE,verbose=TRUE,errorEstimationFunction=binned)
errR <- learnErrors(learnR,nbases=1e8,multithread=2,randomize=FALSE,verbose=TRUE,errorEstimationFunction=binned)
saveRDS(list(forward=errF,reverse=errR),file.path(output,"error_models.rds"))
for(e in list(errF,errR)) stopifnot(all(is.finite(e$err_out)),all(e$err_out>0),all(e$err_out<=1))
pdf(file.path(output,"error_models.pdf"),width=10,height=8)
print(plotErrors(errF,nominalQ=TRUE)+ggplot2::ggtitle("NextSeq binned: forward"))
print(plotErrors(errR,nominalQ=TRUE)+ggplot2::ggtitle("NextSeq binned: reverse"))
dev.off()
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
