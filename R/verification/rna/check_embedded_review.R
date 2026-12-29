# Rscript verification/rna/check_embedded_review.R from research/R in mariner_env
# Coordinate the source-level review with the full inventory. Validate
# the actual line numbers and retain source hashes alongside classifications.
source("shared/precision.R")
root <- "verification/rna"
index <- read.delim("verification/embedded_code.tsv",quote="",colClasses="character")
review <- read.delim(file.path(root,"embedded_review.tsv"),quote="",colClasses="character")
studies <- c("cell_identity","composition","granule_dna","local_rna","long_genes","rna",
             "state_mixture","perturbation_rna")
reviews <- c("age_transfer","audit_methylation","final/rna","final/histone","histone_overlap",
             "integrated","mixture_critique","rna")
opus <- c("chipseeker","genotype_sweep_chromatin","gst_runs","gst_young","meth_result4",
           "meth_result5","snp_blocks","gst_scale","norm_literature","atac_counts","settle_ctrl3",
           "diffbind_runs","crossmark_diffbind","seacr_adult")
roots <- c(paste0("investigations/",studies,"/"),paste0("reviews/",reviews,"/"),
           "reviews/final/gst.md",paste0("reviews/opus_audit/",opus,"/"))
expected <- index[Reduce("|",lapply(roots,function(x) startsWith(index$source,x))),]
stopifnot(!anyDuplicated(review$source),setequal(review$source,expected$source),
          !anyNA(review),all(file.exists(review$section)))
results <- lapply(seq_len(nrow(review)),function(i) {
  p <- review$source[i]
  file <- file.path("..",p)
  found <- expected[expected$source==p,]
  lines <- readLines(file,warn=FALSE)
  stopifnot(all(as.integer(found$line)<=length(lines)))
  for (j in seq_len(nrow(found))) {
    line <- lines[as.integer(found$line[j])]
    token <- if (found$indicator[j]=="here document") "<<" else found$indicator[j]
    if (!grepl(token,line,fixed=TRUE)) stop("Review the source token at ",p," line ",found$line[j])
  }
  data.frame(source=p,sha256=digest::digest(file=file,algo="sha256"),
         total_lines=length(lines),indicators=nrow(found),line_numbers=paste(found$line,collapse=","),
         classification=review$classification[i],section=review$section[i])
})
summary <- do.call(rbind,results)
print(table(summary$classification))
write_precise(summary,file.path(root,"embedded_coverage.tsv"))
cat(sum(summary$indicators),"source indicators in",nrow(summary),"reviewed files\n")
