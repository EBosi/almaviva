#!/usr/bin/env Rscript
# Small direct ShortRead cross-check; no DADA2 inference or filtering.
suppressPackageStartupMessages(library(ShortRead))
root <- "analyses/aviti_run_comparison/ancona_EB0059_v1"
manifest <- read.delim(file.path(root,"input_manifest.tsv"))
samples <- sort(unique(manifest$sample))
chosen <- samples[c(1,2,26,53)]
rows <- list()
for (sample in chosen) for(d in 1:2) {
  path <- manifest$path[manifest$sample==sample & manifest$direction==d]
  stopifnot(length(path)==1)
  astream <- FastqStreamer(path,n=10000); a <- yield(astream,qualityType="Auto");close(astream)
  bstream <- FastqStreamer(path,n=10000); b <- yield(bstream,qualityType="FastqQuality");close(bstream)
  aq <- as(quality(a),"matrix");bq <- as(quality(b),"matrix")
  checks <- c(ids=identical(as.character(id(a)),as.character(id(b))),
    sequence=identical(as.character(sread(a)),as.character(sread(b))),quality=identical(aq,bq))
  stopifnot(all(checks))
  rows[[length(rows)+1]] <- data.frame(sample=sample,direction=d,reads=length(a),
    auto_class=class(quality(a)),forced_class=class(quality(b)),min_Q=min(bq),max_Q=max(bq),
    max_numeric_difference=max(abs(aq-bq)),all_identical=all(checks))
}
write.table(do.call(rbind,rows),file.path(root,"ShortRead_encoding_crosscheck.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
writeLines(capture.output(sessionInfo()),file.path(root,"ShortRead_sessionInfo.txt"))
writeLines(capture.output(print(getFromNamespace(".qualityTypeAuto","ShortRead"))),
  file.path(root,"installed_qualityTypeAuto.txt"))
cat("All eight original-file encoding cross-checks passed.\n")
