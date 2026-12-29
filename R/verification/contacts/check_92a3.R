# Rscript verification/contacts/check_92a3.R from research/R
# Keep all chr19 counts and raw source identifiers exact, and use 1e-15
# for the printed 17-digit fractions. Other statements use their actual
# displayed precision. Input role and genome-wide counts are from 92a.
source("verification/contacts/compare.R")
root <- "../reviews/opus_audit"
folder <- "92_provenance/tables"
read <- function(name) fread(file.path(folder,paste0(name,".tsv")))
records <- read("chr19_records")
pair_sets <- read("validation_chr19")
halves <- read("chr19_halves")
percent <- read("chr19_retained")
prior <- fread(file.path(root,"upstream/verify/results/retention_chr19.tsv"))
checks <- list()
merged <- merge(records,pair_sets,by="library",all=TRUE)
stopifnot(nrow(merged)==32L,!anyNA(merged$bam))
derived <- merged[,.(bam,parquet=paste0(library,".parquet"),A_f66_tlenpos,B_f66_all,C_pairs_any_tlenpos,
                     S_f66_secsupp,P_parquet_chr19=opus_chr19,P_parquet_all=opus_rows,
                     A_over_C,P_over_C=opus_chr19/C_pairs_any_tlenpos)]
checks$all <- check_columns(derived,prior,"all upstream fields",c("bam","parquet"),
      tolerance=1e-15,exact=setdiff(names(prior),c("A_over_C","P_over_C")))
stopifnot(all(merged$B_minus_C==0),all(merged$zero==0),all(merged$S_f66_secsupp==0))
details <- read("tlen_chr19")
checks$probe <- check_columns(halves[library %in% details$library],details,
   "both original BAM probes",c("direction","library"),tolerance=1e-12,exact=setdiff(names(details),"meanspan"))
text <- readLines(file.path(root,"code_main/verify/README.md"))
retention <- readLines(file.path(root,"upstream/verify/README.md"))
scope <- list(P12=pair_sets[!startsWith(library,"RING")],
              "P12 H3K27ac"=pair_sets[startsWith(library,"H3K27ac")],
              RING1B=pair_sets[startsWith(library,"RING")])
observations <- rbindlist(lapply(names(scope),function(k) {
  x <- scope[[k]]
  statement <- paste(sprintf("%.4f",range(x$frac_all)),collapse="–")
  row <- grep(paste0("| ",k," |"),text,fixed=TRUE,value=TRUE)
  data.table(scope=k,n=nrow(x),min=min(x$frac_all),max=max(x$frac_all),statement,
     matched=any(grepl(statement,row,fixed=TRUE)))
}))
limit <- paste(sprintf("%.4f",range(records$A_over_C)),collapse=" to ")
observations <- rbind(observations,data.table(scope="chr19",n=nrow(records),
   min=min(records$A_over_C),max=max(records$A_over_C),statement=limit,
   matched=any(grepl(limit,retention,fixed=TRUE))))
print(observations)
write_precise(observations,"verification/contacts/92a3_fractions.tsv")
stopifnot(all(observations$matched))
probe <- percent[library %in% details$library]
size <- c("lt120","length120to250","gt250")
print(probe)
stopifnot(max(abs(probe[quantity %in% size,positive_minus_negative]))<=.3)
q <- probe[quantity=="q30",sprintf("%.1f%% vs %.1f%%",pos,neg)]
stopifnot(all(vapply(q,function(s) any(grepl(s,text,fixed=TRUE)),TRUE)))
write_comparisons(checks,"92a3.tsv")
