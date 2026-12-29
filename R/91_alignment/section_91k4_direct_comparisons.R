# 91_alignment/section_91k4_direct_comparisons.R
# Which original differential sites survive a native pair or duplicate recount?
# Unit  chromosome and closed start/end in two complete genotype contrasts
# Inputs  seven direct reports, recorded assay depths from 91k3 and 91a run paths
# Outputs  91_alignment/tables/{native_*,p12_depth_*,ring_depth_shifts}.tsv
# Working directory  research/R. Rscript 91_alignment/section_91k4_direct_comparisons.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
out <- "91_alignment/tables"
folder <- file.path(out,"diffbind")
stems <- fread(file.path(out,"runs.tsv"))
keys <- c("seqnames","start","end")
files <- list.files(folder,"_report[.]tsv[.]gz$",full.names=TRUE)
ids <- sub("_report[.]tsv[.]gz$","",basename(files))
stopifnot(length(ids)==7L,!anyDuplicated(ids))

# 91k4.1  Compare each union before restricting to common coordinates -------
# A changed counting option can add or remove intervals from the reported
# set. Fold correlation uses all shared coordinates. Sign agreement uses
# the smaller intersection of sites called significant by both methods.
match_sites <- function(i) {
    name <- ids[i]
    id <- if (startsWith(name,"p12")) "p12ub_250823" else "ring1b_3rep"
    lab <- fread(paste0(stems[run==id,stem],"_diffbind_results.txt"))
    rerun <- fread(files[i])
    stopifnot(!anyDuplicated(lab,by=keys),!anyDuplicated(rerun,by=keys))
    a <- lab[,.(seqnames,start,end,lab_Fold=Fold,lab_q=FDR,lab_present=TRUE)]
    b <- rerun[,.(seqnames,start,end,new_Fold=Fold,new_q=FDR,new_present=TRUE)]
    both <- merge(a,b,by=keys,all=TRUE)
    both[,`:=`(lab_call=!is.na(lab_q) & lab_q<.05,new_call=!is.na(new_q) & new_q<.05,
                 present=!is.na(lab_present) & !is.na(new_present))]
    both[,`:=`(test=name,shared=lab_call & new_call,
                 opposite=lab_call & new_call & sign(lab_Fold)!=sign(new_Fold))]
    both
}
joined <- rbindlist(lapply(seq_along(files),match_sites))
summary <- joined[,.(rows=sum(!is.na(new_present)),shared_rows=sum(present),
       lab_called=sum(lab_call),calls=sum(new_call),up=sum(new_call & new_Fold>0),
       down=sum(new_call & new_Fold<0),shared_calls=sum(shared),lost=sum(lab_call & !new_call),
       added=sum(new_call & !lab_call),jaccard=sum(shared)/sum(lab_call | new_call),
       sign_disagreements=sum(opposite),spearman=cor(lab_Fold[present],new_Fold[present],method="spearman")),by=test]
print(summary)
write_precise(summary,file.path(out,"native_comparisons.tsv"))
write_precise(joined,file.path(out,"native_members.tsv.gz"))

# 91k4.2  Did quality exclusion act equally on both genotypes? -------------
# Denominators include off-peak reads. Calculate both the pooled fraction
# and the mean across four library-specific fractions.
read_size <- function(test) fread(file.path(folder,paste0(test,"_sizes.tsv")))
before <- read_size("p12_sumTRUE_q0")
after <- read_size("p12_sumTRUE_q15")
loss <- merge(before,after,by="library",suffixes=c("_all","_q15"),all=TRUE)
stopifnot(!anyNA(loss),nrow(loss)==8)
loss[,`:=`(label=ifelse(startsWith(library,"ctrl"),"ctrl","mut"),
           fraction=1-records_q15/records_all)]
pooled <- loss[,.(all=sum(records_all),q15=sum(records_q15),
                  pooled=1-sum(records_q15)/sum(records_all),mean=mean(fraction)),by=label]
pooled[,shift:=log2((all[label=="mut"]/all[label=="ctrl"])/(q15[label=="mut"]/q15[label=="ctrl"]))]
print(pooled)
write_precise(loss,file.path(out,"p12_depth_loss.tsv"))
write_precise(pooled,file.path(out,"p12_depth_aggregate.tsv"))

# 91k4.3  Can duplicate removal move a paired comparison in either direction?
# In RING1B peak changes and total-depth offsets need not have the same sign.
a <- read_size("ring1b_sumTRUE_q15")
b <- read_size("ring1b_sumTRUE_q15_dedup")
ring <- merge(a,b,by="library",suffixes=c("_all","_dedup"),all=TRUE)
ring[,`:=`(pair=as.integer(sub("^.*([123])$","\\1",library)),ctrl=startsWith(library,"ctrl"))]
shifts <- ring[,.(before=log2(records_all[!ctrl]/records_all[ctrl]),
                   after=log2(records_dedup[!ctrl]/records_dedup[ctrl])),by=pair]
shifts[,shift:=after-before]
print(shifts)
write_precise(shifts,file.path(out,"ring_depth_shifts.tsv"))
cat("Saved native site memberships and normalization checks in",out,"\n")
