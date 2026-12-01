#!/usr/bin/env Rscript
# A controlled encoding diagnostic, without relearning errors or inferring ASVs.
suppressPackageStartupMessages(library(dada2))
suppressPackageStartupMessages(library(ShortRead))
root <- "analyses/three_platform_mock"
out <- file.path(root, "aviti_encoding_diagnosis_v1")
stopifnot(file.exists(file.path(out,"byte_validation.json")))
dest <- file.path(out,"r_validation")
stopifnot(!dir.exists(dest)); dir.create(dest)
writeLines(capture.output(sessionInfo()), file.path(out,"sessionInfo.txt"))
writeLines(capture.output(print(getFromNamespace(".qualityTypeAuto","ShortRead"))),
           file.path(out,"installed_ShortRead_qualityTypeAuto.txt"))
readrows <- list(); filterrows <- list(); dereprows <- list(); heads <- list()
table_out <- function(rows, name) write.table(do.call(rbind,rows),file.path(out,name),
  sep="\t",row.names=FALSE,quote=FALSE)
readcheck <- function(path, stage, sample, direction, method="none") {
  a <- readFastq(path, qualityType="Auto")
  b <- readFastq(path, qualityType="FastqQuality")
  con <- gzfile(path,"rt"); lines <- readLines(con); close(con)
  stopifnot(length(lines) %% 4 == 0)
  idx <- seq(1,length(lines),4)
  # Independent text decoding: no ShortRead quality autodetection in this branch.
  expected <- do.call(rbind,lapply(lines[idx+3],function(z) utf8ToInt(z)-33L))
  aq <- as(quality(a),"matrix"); bq <- as(quality(b),"matrix")
  checks <- c(ids=identical(as.character(id(a)),as.character(id(b))),
    sequence=identical(as.character(sread(a)),as.character(sread(b))),
    numeric_quality=isTRUE(all.equal(aq,bq)),
    numeric_quality_matches_bytes=isTRUE(all.equal(unname(bq),unname(expected))),
    sequence_matches_bytes=identical(as.character(sread(b)),lines[idx+1]),
    ids_match_bytes=identical(as.character(id(b)),substring(lines[idx],2)))
  stopifnot(all(checks))
  readrows[[length(readrows)+1]] <<- data.frame(stage=stage,sample=sample,direction=direction,
    method=method,reads=length(a),auto_class=class(quality(a)),forced_class=class(quality(b)),
    min_Q=min(bq),max_Q=max(bq),max_numeric_difference=max(abs(aq-bq)),
    all_checks=all(checks))
}
derepcheck <- function(path, stage, sample, direction, method) {
  a <- derepFastq(path,qualityType="Auto")
  b <- derepFastq(path,qualityType="FastqQuality")
  checks <- c(uniques=identical(a$uniques,b$uniques),
    quals=identical(a$quals,b$quals),map=identical(a$map,b$map))
  stopifnot(all(checks))
  dereprows[[length(dereprows)+1]] <<- data.frame(stage=stage,sample=sample,
    direction=direction,method=method,reads=sum(a$uniques),unique_sequences=length(a$uniques),
    unique_counts_identical=checks[1],quality_matrices_identical=checks[2],maps_identical=checks[3])
}
samples <- c(paste0("Mock",1:5),"NegCtrl")
for(s in samples) {
  common <- file.path(root,if(s=="NegCtrl") "comparison_v1/common_inputs/AVITI" else
    "yield_explanation_v1/samples/AVITI",paste0(s,"_R",1:2,".fastq.gz"))
  for(d in 1:2) {
    readcheck(file.path(out,"raw_subset",paste0(s,"_R",d,".fastq.gz")),"delivered_raw_subset",s,d)
    readcheck(common[d],"common_input_subset",s,d)
  }
  for(method in c("almaviva","figaro")) {
    trunc <- if(method=="almaviva") c(219,229) else c(172,276)
    ee <- if(method=="almaviva") c(3.2,4) else c(5,2)
    counts <- list(); paths <- list()
    for(mode in c("Auto","FastqQuality")) {
      path <- file.path(dest,method,mode);dir.create(path,recursive=TRUE,showWarnings=FALSE)
      paths[[mode]] <- file.path(path,paste0(s,"_R",1:2,".fastq.gz"))
      counts[[mode]] <- filterAndTrim(common[1],paths[[mode]][1],common[2],paths[[mode]][2],
        truncLen=trunc,trimLeft=0,maxEE=ee,truncQ=2,maxN=0,minLen=20,rm.phix=FALSE,
        rm.lowcomplex=0,compress=TRUE,multithread=FALSE,OMP=FALSE,matchIDs=TRUE,qualityType=mode)
    }
    stopifnot(identical(unname(counts[[1]]),unname(counts[[2]])))
    for(d in 1:2) {
      a <- readFastq(paths[[1]][d],qualityType="FastqQuality")
      b <- readFastq(paths[[2]][d],qualityType="FastqQuality")
      stopifnot(identical(as.character(id(a)),as.character(id(b))),
        identical(as.character(sread(a)),as.character(sread(b))),
        identical(as(quality(a),"matrix"),as(quality(b),"matrix")))
      readcheck(paths[[1]][d],"refiltered_subset",s,d,method)
      derepcheck(paths[[1]][d],"refiltered_subset",s,d,method)
    }
    paired <- lapply(paths[[1]],function(p) sub(" .*","",as.character(id(readFastq(p,qualityType="FastqQuality")))))
    stopifnot(identical(paired[[1]],paired[[2]]))
    filterrows[[length(filterrows)+1]] <- data.frame(sample=s,method=method,
      input_pairs=counts[[1]][1,1],auto_retained=counts[[1]][1,2],phred33_retained=counts[[2]][1,2],
      retained_ids_sequences_qualities_identical=TRUE,pair_ids_match=TRUE)
    # The installed heuristic examines the first 10000 reads of each yielded chunk.
    # Every original AVITI filtered file has <1e6 reads, so derepFastq used one chunk.
    original_dir <- file.path(root,"comparison_v1/dada2/AVITI",method)
    tracking <- read.delim(file.path(original_dir,"tracking.tsv"))
    nreads <- tracking$filtered_pairs[match(s,tracking$sample)]
    stopifnot(nreads < 1e6)
    for(d in 1:2) {
      src <- file.path(original_dir,"filtered",paste0(s,"_R",d,".fastq.gz"))
      con <- gzfile(src,"rt"); lines <- readLines(con,n=40000);close(con)
      dst <- file.path(dest,paste0("original_",method,"_",s,"_R",d,".fastq.gz"))
      con <- gzfile(dst,"wt");writeLines(lines,con);close(con)
      readcheck(dst,"original_filtered_detection_window",s,d,method)
      derepcheck(dst,"original_filtered_detection_window",s,d,method)
      heads[[length(heads)+1]] <- data.frame(method=method,sample=s,direction=d,
        original_reads=nreads,examined_reads=length(lines)/4,derep_chunk_size=1e6,
        covers_whole_autodetection_window=TRUE)
    }
  }
  cat(s,"PASS\n")
}
# A deliberately ambiguous all-Q45 control shows this test can detect Auto failure.
synthetic <- file.path(dest,"synthetic_Q45.fastq.gz")
con <- gzfile(synthetic,"wt")
writeLines(c("@synthetic",paste(rep("ACGT",56),collapse=""),"+",paste(rep("N",224),collapse="")),con);close(con)
a <- readFastq(synthetic,qualityType="Auto");b <- readFastq(synthetic,qualityType="FastqQuality")
aq <- as(quality(a),"matrix");bq <- as(quality(b),"matrix")
stopifnot(all(aq==14),all(bq==45))
table_out(list(data.frame(scope="synthetic only",auto_class=class(quality(a)),
  forced_class=class(quality(b)),auto_Q=aq[1,1],forced_Q=bq[1,1])),"positive_control.tsv")
table_out(readrows,"reader_comparison.tsv")
table_out(filterrows,"filter_comparison.tsv")
table_out(dereprows,"derep_comparison.tsv")
table_out(heads,"original_detection_windows.tsv")
writeLines("All encoding, filter, lineage-field and dereplication checks passed.",file.path(out,"R_VALIDATION_PASSED"))
