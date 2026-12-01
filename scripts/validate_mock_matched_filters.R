#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(dada2))
root <- "analyses/three_platform_mock/yield_explanation_v1"
pred <- read.delim(file.path(root,"matched_filters.tsv"),check.names=FALSE)
out <- file.path(root,"dada2_filter_validation")
stopifnot(!dir.exists(out));dir.create(out)
rows <- list()
for(tech in c("AVITI","MiSeq","NextSeq")) {
  cases <- c(paste0("common_224_224_EE",c(1,2,4,8)),paste0(tech,c("_almaviva","_figaro")))
  for(case in cases) {
    p <- pred[pred$technology==tech & pred$case==case,]
    stopifnot(nrow(p)==5)
    f <- file.path(root,"samples",tech,paste0(p$sample,"_R1.fastq.gz"))
    r <- file.path(root,"samples",tech,paste0(p$sample,"_R2.fastq.gz"))
    dest <- file.path(out,tech,case);dir.create(dest,recursive=TRUE)
    ff <- file.path(dest,basename(f));rr <- file.path(dest,basename(r))
    counts <- filterAndTrim(f,ff,r,rr,truncLen=c(p$truncF[1],p$truncR[1]),trimLeft=0,
      maxEE=c(p$eeF[1],p$eeR[1]),truncQ=2,maxN=0,minLen=20,rm.phix=FALSE,
      rm.lowcomplex=0,compress=TRUE,multithread=FALSE,matchIDs=TRUE)
    stopifnot(all(counts[,1]==p$pairs),all(counts[,2]==p$passed))
    rows[[length(rows)+1]] <- data.frame(technology=tech,case=case,sample=p$sample,
      predicted=p$passed,dada2_retained=counts[,2],difference=counts[,2]-p$passed)
    cat(tech,case,"PASS\n")
  }
}
write.table(do.call(rbind,rows),file.path(root,"filter_validation.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
writeLines(capture.output(sessionInfo()),file.path(root,"filter_validation_sessionInfo.txt"))
