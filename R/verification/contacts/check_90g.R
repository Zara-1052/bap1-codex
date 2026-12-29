# Rscript verification/contacts/check_90g.R
source("verification/contacts/compare.R")
v <- "../reviews/opus_audit/genotype_sweep_dna_hic_rna/verify"
out <- "90_genotype/tables"
read <- function(f) fread(file.path(out,f))
checks <- list()
# The verifier prints individual ratios to three decimals and the pooled
# reference to five significant figures. Rounded sets are compared exactly.
ref <- fread(file.path(v,"results/evoc_retention_verify.tsv"))
a <- read("retention.tsv")[assay=="evoC_CG"]
a[,retention:=as.numeric(sprintf("%.5g",retention))]
checks$evoc <- check_columns(a,ref,"pooled counts",keys=c("stage","library"))
sub <- readLines(file.path(v,"logs/evoc_subwindow.log"))
parts <- fread(text=paste(sub[3:11],collapse="\n"),sep=" ",header=TRUE)
b <- read("core_subwindows.tsv")
b[,`:=`(core_EMspan=round(core_EMspan,3),core_3prime=round(core_3prime,3))]
checks$regions <- check_columns(b,parts,"subregions",keys="library")
log <- readLines(file.path(v,"logs/evoc_check.log"))
rows <- fread(text=paste(grep("^[0-9]{8} +",log,value=TRUE),collapse="\n"),header=FALSE,
              sep=" ",col.names=c("pos","relative"))
one <- read("core_positions.tsv")[library=="evoC-Bap1-mut-F-B2"]
one[,relative:=round(relative,3)]
checks$per_site <- check_columns(one,rows,"individual positions",keys="pos")
med <- strsplit(trimws(grep(": per-CpG median",log,value=TRUE))," ")
prior <- rbindlist(lapply(med,function(x) data.table(library=sub(":$","",x[1]),
                         median=as.numeric(sub(",","",x[4])),full=as.numeric(x[6]))))
d <- read("core_robustness.tsv")
checks$median <- check_columns(d[,.(library,median=round(median,3),full=round(full,3))],prior,
                               "pool medians",keys="library")
extrema <- grep("leave-one-core-CpG",log,value=TRUE)
pair <- strsplit(sub(" .*","",sub("^.*range ","",extrema)),"-")[[1]]
checks$omit <- check_columns(d[library=="evoC-Bap1-mut-F-B2",
      .(minimum=round(leave_min,4),maximum=round(leave_max,4))],
      data.table(minimum=as.numeric(pair[1]),maximum=as.numeric(pair[2])),"leave-one-out endpoints")
x <- read("matched_pools.tsv")[sample=="evoC-Bap1-mut-F-B2"]
checks$matched <- check_columns(x[,.(tags,em_sample,gap=round(log_from_labels,3),
                        shared=round(shared_log_difference,2),z=round(z,1))],
        data.table(tags="3193,3198,3194",em_sample="mut_F2",gap=.656,shared=.53,z=2.7),
        "G3 and G4 measurements as printed in the verification note")
# Confirm the unrounded difference directly. The inputs are the exact
# tabix recount and feature sums, independent of the three-decimal labels.
em <- fread(file.path(v,"results/em_recount.tsv"))
em_ref <- em[startsWith(pool,"ctrl"),sum(core)/sum(flank)]
raw_log <- log(ref[library=="evoC-Bap1-mut-F-B2",(core/flank)/(ref_core/ref_flank)]) -
           log(em[pool=="mut_F2",(core/flank)/em_ref])
checks$exact <- check_columns(x,data.table(log_difference=raw_log),
    "G3 reconstructed from integer counts",tolerance=1e-14)
write_comparisons(checks,"90g.tsv")
