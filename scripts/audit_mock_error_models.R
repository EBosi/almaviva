#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(dada2))
root <- "analyses/three_platform_mock"
out <- file.path(root,"quality_binning_audit_v1")
stopifnot(dir.exists(out))
rows <- list(); info <- list()
pdf(file.path(out,"dada2_error_models.pdf"),width=10,height=8)
for(tech in c("AVITI","MiSeq","NextSeq")) for(method in c("almaviva","figaro")) {
  e <- readRDS(file.path(root,"comparison_v1/dada2",tech,method,"error_models.rds"))
  for(direction in names(e)) {
    obj <- e[[direction]]; tr <- obj$trans; fit <- obj$err_out
    p <- plotErrors(obj,nominalQ=TRUE) + ggplot2::ggtitle(paste(tech,method,direction))
    print(p)
    info[[length(info)+1]] <- data.frame(technology=tech,method=method,direction=direction,
      rounds=length(obj$err_in),q_max=max(as.numeric(colnames(fit))),
      finite_fit=all(is.finite(fit)),transition_bases=sum(tr))
    for(base in c("A","C","G","T")) {
      from <- paste0(base,"2",c("A","C","G","T")); tot <- colSums(tr[from,,drop=FALSE])
      for(target in setdiff(c("A","C","G","T"),base)) {
        transition <- paste0(base,"2",target)
        rows[[length(rows)+1]] <- data.frame(technology=tech,method=method,direction=direction,
          transition=transition,q=as.numeric(colnames(tr)),opportunities=tot,
          inferred_errors=tr[transition,],observed_inferred_rate=tr[transition,]/tot,
          fitted_rate=fit[transition,],nominal_substitution_rate=10^(-as.numeric(colnames(tr))/10)/3)
      }
    }
  }
}
dev.off()
writeLines(capture.output(warnings()),file.path(out,"plot_warnings.txt"))
write.table(do.call(rbind,rows),file.path(out,"dada2_transition_fit.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
write.table(do.call(rbind,info),file.path(out,"dada2_model_summary.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"R_sessionInfo.txt"))
writeLines(c("Inferred errors are DADA2 assignments, not independent known errors.",
 "Only observed Q with sufficient counts support fit diagnostics; dereplication can create intermediate qualities.",
 paste("Installed version",packageVersion("dada2")),
 paste("makeBinnedQualErrfun available:",exists("makeBinnedQualErrfun",asNamespace("dada2")))),file.path(out,"error_model_notes.txt"))
