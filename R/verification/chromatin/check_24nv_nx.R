# New exact-slot calculations. The historical numbers were checked
# against the archive in the main scripts. Check the revised masks
# directly from raw 50 bp slots, all re-fitted BH families, method IDs,
# design columns and sign differences separately here.
library(data.table)
source("24_normalization/bin_matrices.R")
source("verification/chromatin/compare_tables.R")
source("shared/decimal_input.R")
root <- "24_normalization/tables"
base <- "../reviews/opus_audit/norm_compare"
ref <- file.path(base,"results")
audit <- file.path(base,"verify/results")
read_section <- function(path,chars=character()) {
  d <- fread(path,integer64="double",na.strings=c("NA",""),colClasses=if (length(chars)) list(character=chars) else NULL)
  for (key in names(d)[vapply(d,is.character,TRUE)])
    set(d,i=which(d[[key]]==""),j=key,value=NA_character_)
  d
}

source("24_normalization/peak_models.R")
exact <- file.path(root,"exact")
record <- list()
for (kind in c("adult","esc")) {
  bins <- readRDS(bin_file(root,kind))
  comparison <- rbindlist(lapply(mouse_autosomes,function(chr) {
    y <- readRDS(file.path(root,"masks",paste0(kind,"_",chr,".rds")))
    count <- colSums(windows(y$readable,200L))
    count100 <- colSums(windows(y$readable,2000L))
    width <- pmin(100L,nrow(y$bins1)-(seq_along(count100)-1L)*100L)
    data.table(chrom=chr,n=length(count),changes=sum((count>=100L)!=(y$bins10$rf>=.5)),
               exact=sum(count>=100L),at_half=sum(count==100L),
               retained100=sum(count100>=10L*width))
  }))
  old <- read_section(file.path(exact,paste0(kind,"_changed_bins.tsv")))
  stopifnot(sum(comparison$changes)==nrow(old),all(old$rf_direct==.5))
  record[[kind]] <- comparison
}
summary <- rbindlist(record,idcol="system")
print(summary[,lapply(.SD,sum),by=system,.SDcols=3:7])
fwrite(summary,"verification/chromatin/24nv_exact_bins.tsv",sep="\t")
model_counts <- read_section(file.path(exact,"calls_by_mark.tsv"))
all_calls <- list()
for (assay in marks) {
  tested <- read_section(file.path(exact,paste0("peak_calls_",assay,".tsv")))
  rows <- model_counts[mark==assay]
  cohort <- readRDS(file.path(root,"fits",assay,"cohort.rds"))
  for (i in seq_len(nrow(rows))) {
    choice <- rows[i]
    fit <- readRDS(choice$model)
    prior <- readRDS(file.path(root,"fits",assay,paste0(choice$method,"__",choice$design,".rds")))
    d <- fit$tested
    stopifnot(all(fit$design==cohort[[choice$design]]),all(fit$effective_size==cohort$units$N*2^(-fit$scale)),
              nrow(d)==rowSums(matrix(cohort$kept,nrow=1L)),
              all(abs(p.adjust(d$PValue,"BH")-d$FDR)<1e-12),
              sum(d$call!=prior$tested$call)==choice$calls,
              sum(sign(d$logFC)!=sign(prior$tested$logFC))==choice$signs,
              sum(d$call=="up")==choice$up_after,sum(d$call=="down")==choice$down_after)
    all_calls[[choice$model]] <- data.table(mark=assay,method=choice$method,design=choice$design,
                   n=nrow(d),up=sum(d$call=="up"),down=sum(d$call=="down"),changed=choice$calls)
  }
}
calls <- rbindlist(all_calls)
stopifnot(nrow(calls)==66L)
fwrite(calls,"verification/chromatin/24nw_families.tsv",sep="\t")
print(calls[changed>0L])
precise <- read_section(file.path(exact,"class_changes.tsv.gz"))
stopifnot(all(abs(precise$effect_after-precise$share_effect_after-precise$S_after)<1e-12),
          all(precise$changed_sign==(sign(precise$effect_before)!=sign(precise$effect_after))))
print(precise[release=="main" & changed_sign==TRUE,.N,by=.(mark,method)])
res <- read_section(file.path(exact,"resolution_changes.tsv"))
print(res[changed_sign==TRUE])
cat("All revised model families and scale contributions confirmed\n")

