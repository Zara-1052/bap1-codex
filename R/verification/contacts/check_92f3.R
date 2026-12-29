# Rscript verification/contacts/check_92f3.R
source("verification/contacts/compare.R")
p <- "92_provenance/tables/checks"
ref <- "../reviews/opus_audit/code_main"
read <- function(name) fread(file.path(p,paste0(name,".tsv")))
checks <- list()
r <- read("timing_range")
f <- read("timing_fraction")
for (version_id in c("historical","full")) {
    file <- if (version_id=="full") "fixedfrag" else "original_counts"
    saved <- fread(file.path(ref,"results",paste0("temporal_audit_",file,"_groups.tsv")))[group=="canonical_ubUp_acDown"]
    columns <- unique(r$variable)
    expected <- rbindlist(lapply(columns,function(k) {
        x <- saved[[k]]
        data.table(variable=k,n=length(x),mean=mean(x),minimum=min(x),maximum=max(x))
    }))
    checks[[version_id]] <- check_columns(r[version==version_id],expected,paste(version_id,"ranges"),
                                        keys="variable",exact="n",tolerance=1e-12)
    expected <- saved[,.(ub=sum(p12_ub)/sum(adult_ub_heldout),ac=sum(p12_ac)/sum(adult_ac_heldout),
          pooled_ub=sum(p12_ub_ros)/sum(adult_ub_heldout_ros),pooled_ac=sum(p12_ac_ros)/sum(adult_ac_heldout_ros))]
    checks[[paste0(version_id,"_ratio")]] <- check_columns(f[version==version_id],expected,
            paste(version_id,"canonical ratio"),tolerance=1e-12)
}
log <- readLines(file.path(ref,"verify/logs/small_checks.log"))
dec <- fread(text=paste(grep("^[0-9] +[-.0-9]+ ",log,value=TRUE),collapse="\n"),
        header=FALSE,col.names=c("q","ub_eff_heldout","ac_eff"))
checks$deciles <- check_columns(read("ctrl_deciles")[,.(q,ub_eff_heldout=round(ub_eff_heldout,4),
                    ac_eff=round(ac_eff,4))],dec,"reuse deciles",keys="q")
checks$ac <- check_columns(read("ac_support")[,.(n=sum(n),overlap=sum(overlap))],
                     data.table(n=19105L,overlap=0L),"adjacent peaks")
checks$pc <- check_columns(read("directions"),data.table(stage=c("P13","adult"),rows=95394L,
            missing=0L,dirty=6946L),"PC1 support",keys="stage")
ring <- fread(text=paste(trimws(grep("RING1B_",log,value=TRUE)),collapse="\n"),header=FALSE,
              col.names=c("library","full","half_rows","full_rows","fraction"))
checks$ring <- check_columns(read("ring_halves")[,fraction:=round(fraction,5)],ring,
                            "whole RING1B libraries",keys="library")
checks$consumers <- check_columns(read("redteam_fields"),data.table(script=c("count_all.py","claim2_activity.py"),
       fields=c("","base_ok,ctrl_adult_ac_cpm"),n=c(0,2)),"red team consumers",keys="script")
write_comparisons(checks,"92f3.tsv")
