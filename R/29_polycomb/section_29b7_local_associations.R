# 29_polycomb/section_29b7_local_associations.R
# Which measurements covary with the H3K27me3 response at active gains?
# Unit    a training-chromosome summit with adequate flanks, within one of five overlapping groups
# Inputs  29b1–b3 landmark and ring panels, 29b5 early antibody alternatives
# Outputs 29_polycomb/tables/screen/ site traces, associations, exploratory leaders and label sensitivity
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29b7_local_associations.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/landmark_tables.R")
out <- "29_polycomb/tables/screen"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
targets <- c("me3_d","me3_ld","me3_a_d","focal_d")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29b7.1  Ask what distinguishes active gains with different me3 responses ----
# This exploratory screen precedes balanced comparisons. It deliberately
# retains related measures such as the outcome's own split halves.
# The focal response subtracts the 11–50 kb flank from the 4 kb response.
local <- landmark_set()
fields <- c("left_tiles","right_tiles",main_flank_fields(local))
distal <- flank_table(fields=fields)
sites <- attach_flanks(local,distal)
d <- sites[direction=="gain" & epi_ac & f_adequate]
d[,focal_d:=float32(me3_d-f_me3_d)]
stopifnot(!any(d$held))
cat(nrow(d),"eligible training gains with control acetylation and 70% of tiles on each side\n")
traces <- d[,.(landmark,chrom,center,Fold,me3_d,me3_a_d,me3_b_d,f_me3_a_d,f_me3_b_d,
               epi_me3,epi_me3_mut,nref,tss_dist,ac_d,ub_d,pc_d,k36me2_c,k36me3_c,sum_d,hmc_d,rna_cov_change)]
print(head(traces))
write_precise(traces,file.path(out,"screen_traces.tsv.gz"))
subsets <- list(all=d$eligible,ac_loss=d$ac_loss,no_me3=!d$epi_me3,
                distal=d$tss_dist>2000L & !d$cgi,promoter=d$tss_dist<=2000L)
stopifnot(!anyNA(unlist(subsets)))
fwrite(cbind(d[,.(landmark)],as.data.table(subsets)),file.path(out,"association_groups.tsv.gz"),sep="\t")

# 29b7.2  Control for missingness separately for each pair of measurements ----
# The two decile tails include ties. For a binary feature, one tail can
# contain the whole population. Inspect those denominators before using
# a high-minus-low mean.
association <- function(x,y) {
  keep <- is.finite(x) & is.finite(y)
  x <- as.numeric(x[keep])
  y <- y[keep]
  if (length(x)<25L || min(x)==max(x)) return(NULL)
  threshold <- quantile(x,c(.1,.9),names=FALSE)
  low <- x<=threshold[1L]
  high <- x>=threshold[2L]
  list(n=length(x),rho=cor(x,y,method="spearman"),r=cor(x,y),
       p10=threshold[1L],p90=threshold[2L],nlo=sum(low),nhi=sum(high),meanlo=mean(y[low]),meanhi=mean(y[high]))
}
print(association(d$k36me2_c,d$me3_d))
predictors <- names(d)[vapply(d,function(v) is.numeric(v) || is.logical(v),TRUE)]
scan_group <- function(group,data,variables) {
  keep <- subsets[[group]]
  rows <- lapply(targets,function(outcome) {
    y <- data[[outcome]][keep]
    stats <- lapply(variables,function(k) association(data[[k]][keep],y))
    names(stats) <- variables
    rbindlist(stats,idcol="feature")
  })
  rbindlist(setNames(rows,targets),idcol="target")[,group:=group]
}
training_scan <- function(data,variables) {
  groups <- names(subsets)
  pieces <- parallel::mclapply(groups,scan_group,data=data,variables=variables,
                               mc.cores=workers,mc.preschedule=FALSE)
  bad <- which(!vapply(pieces,is.data.frame,TRUE))
  if (length(bad)) stop(groups[bad[1L]]," ",pieces[[bad[1L]]])
  rbindlist(pieces)
}
results <- training_scan(d,predictors)
write_precise(results,file.path(out,"screen_associations.tsv"))
# The historical console selected 16 leaders after a small set of
# exclusions. Preserve this display separately from the full scan.
show <- results[target=="me3_d" & !grepl("^me3|^f_me3|_me3_mut|historic|focal_d|^e_me3_gain",feature)]
leaders <- show[,head(.SD[order(-abs(rho))],16L),by=group]
print(leaders[group=="all",.(feature,n,rho,r,meanlo,meanhi)])
write_precise(leaders,file.path(out,"leaders.tsv"))

# 29b7.3  Recalculate just the altered regional and local antibody fields ----
# Both early H2A.Zac and H2A.Zub assignment alternatives preserve
# site IDs, subset definitions, all outcomes and all other covariates.
changed <- grep("^(f_)?e_z(ac|ub)_",predictors,value=TRUE)
alternative <- list()
for (version in identity_options[-1L]) {
  local_values <- readRDS(file.path(assign_root,"means_ub_local.rds"))
  adjusted <- copy(d)
  local_names <- intersect(changed,names(local_values[[version]]))
  rows <- match(adjusted$row,local_values$row)
  regional <- rbindlist(lapply(chromosome_set("training"),function(chr) {
    x <- readRDS(file.path(assign_root,paste0("means_k11_50_",chr,".rds")))
    cbind(data.table(landmark=x$landmark),x[[version]])
  }))
  flanking_names <- changed[startsWith(changed,"f_")]
  index <- match(adjusted$landmark,regional$landmark)
  stopifnot(!anyNA(rows),!anyNA(index))
  adjusted[,(local_names):=local_values[[version]][rows,local_names,with=FALSE]]
  adjusted[,(flanking_names):=regional[index,sub("^f_","",flanking_names),with=FALSE]]
  alternative[[version]] <- training_scan(adjusted,changed)
}
updated <- rbindlist(alternative,idcol="version")
comparison <- merge(updated,results[feature %in% changed,.(group,target,feature,original=rho)],
                    by=c("group","target","feature"))
comparison[,change:=rho-original]
print(comparison[group=="all" & target=="me3_d" & feature %in% c("e_zac_d","e_zub_d"),
                 .(version,feature,original,rho,change)])
write_precise(comparison,file.path(out,"early_associations.tsv"))
cat("Saved",nrow(results),"historical and",nrow(comparison),"alternative associations in",out,"\n")
