# 92_provenance/section_92d_estimators.R
# Does averaging per-site ratios change the apparent direction of development?
# Unit  one peak, one date and a control H3K27ac decile or held-out group
# Inputs  92b2 and 92c memberships, 22h decile figure, 24 scale input sums
# Outputs  92_provenance/tables/time/{panel_*,estimators_*,ac_level_check}.tsv
# Working directory  research/R. Rscript 92_provenance/section_92d_estimators.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/temporal_effects.R")
out <- "92_provenance/tables/time"
release <- readRDS(file.path(out,"recounts.rds"))$half
members <- readRDS(file.path(out,"timing_memberships.rds"))
splits <- fread(file.path(out,"splits.tsv"))[version=="half"]
lab <- fread("24_scale/tables/lab_scale_class_sums.tsv")
active <- fread("22_ubiquitin/tables/temporal/figure_panelD.tsv")
historical <- fread("22_ubiquitin/tables/historical/temporal/level_strata.tsv")
counts <- release$counts
meta <- release$metadata
stopifnot(identical(rownames(counts),rownames(members$membership)),identical(colnames(counts),meta$name))
ac <- select_libraries(meta,"ac","adult")
ub <- select_libraries(meta,"ub","adult")
eligible <- rowSums(counts[,ac])>=60 & rowSums(counts[,ub])>=60

# 92d.1  A common offset requires matching the two averaging rules -----------
# The reported class total uses the log of an arithmetic mean, whereas
# the depth comparison averages log shares. A ratio of sums supplies an
# exact common-denominator decomposition, with different library weights.
fields <- c("me3_only","quiet","quiet_inter","quiet_genic","active","flank","ub_other")
x <- melt(lab,id.vars=c("lib","genotype","date","readable"),measure.vars=fields,
         variable.name="class",value.name="amount",variable.factor=FALSE)
averages <- x[,{
    m <- genotype=="Mut"
    log_ratio <- function(x) log2(mean(x[m])/mean(x[!m]))
    list(lab_scale=log_ratio(amount),offset_readable=log_ratio(readable),
         share_meanlog=mean(log2(amount[m]/readable[m]))-mean(log2(amount[!m]/readable[!m])),
         share_logmean=log_ratio(amount/readable),
         share_pooled=log2((sum(amount[m])/sum(readable[m]))/(sum(amount[!m])/sum(readable[!m]))))
},by=.(date,class)]
averages[,`:=`(lab_minus_offset_minus_share_meanlog=lab_scale-offset_readable-share_meanlog,
                lab_minus_offset_minus_share_logmean=lab_scale-offset_readable-share_logmean,
                exact_residual=lab_scale-offset_readable-share_pooled)]
print(averages[,.(mean_log=mean(share_meanlog),log_mean=mean(share_logmean),
                  maximum_mismatch=max(abs(lab_minus_offset_minus_share_meanlog))),by=class])
write_precise(averages,file.path(out,"panel_A_scale.tsv"))

# 92d.2  Two ways to pool sites in one comparison --------------------------
# One estimator pools molecules across libraries before division by depth.
# The other gives each library the same weight within date. Both compare
# pooled signal within the set of sites before averaging over dates.
pooled_effect <- function(names,use,equal) {
    s <- meta[match(names,name)]
    amount <- colSums(counts[use,names,drop=FALSE])
    s[,total:=amount[name]]
    groups <- s[,.(share=if (equal) mean(total/readable_total) else sum(total)/sum(readable_total)),
                by=.(date,genotype)]
    wide <- dcast(groups,date~genotype,value.var="share")
    mean(log2(wide$mut/wide$ctrl))
}
normalize <- function(pc) sweep(counts+pc,2,meta$readable_total,"/")*1e6
dates <- sort(unique(meta[name %in% ac,date]))
rows <- assignments <- list()
for (pc in c(.5,.1,2)) {
    cpm <- normalize(pc)
    ub_effect <- genotype_effect(cpm,meta,ub)
    for (day in dates) {
        # Change the offset before assigning ties. The selecting date
        # does not contribute to the held adult H3K27ac response.
        controls <- select_libraries(meta,"ac","adult",day,"ctrl")
        held <- select_libraries(meta,"ac","adult",setdiff(dates,day))
        strata <- rep(NA_integer_,length(eligible))
        strata[eligible] <- expression_decile(log2(rowMeans(cpm[eligible,controls,drop=FALSE])))
        ac_effect <- genotype_effect(cpm,meta,held)
        tag <- paste(day,pc)
        assignments[[tag]] <- data.table(date=day,pc,id=rownames(counts),decile=strata)
        rows[[tag]] <- rbindlist(lapply(0:9,function(q) {
            selected <- which(strata==q)
            data.table(date=day,pc,q,n=length(selected),
              ub_mol=mean(ub_effect[selected]),ac_mol=mean(ac_effect[selected]),
              ub_ros=pooled_effect(ub,selected,TRUE),ac_ros=pooled_effect(held,selected,TRUE),
              ub_depth=pooled_effect(ub,selected,FALSE),ac_depth=pooled_effect(held,selected,FALSE))
        }))
    }
}
by_date <- rbindlist(rows)
curve <- by_date[,lapply(.SD,mean),by=.(pc,q),
                .SDcols=c("ub_mol","ac_mol","ub_ros","ac_ros","ub_depth","ac_depth")]
profile <- curve[pc==.5,.(decile=q+1L,ub_mol,ac_mol,ub_ros,ac_ros)]
# Figure deciles in 22h are zero-based, so attach by that exact label.
profile[,`:=`(fig_ub=active$ub[match(decile-1,active$q)],fig_ac=active$ac[match(decile-1,active$q)])]
print(profile)
write_precise(rbindlist(assignments),file.path(out,"panel_D_assignments.tsv.gz"))
write_precise(by_date,file.path(out,"panel_D_by_date.tsv"))
write_precise(profile,file.path(out,"estimators_panelD.tsv"))

# 92d.3  Keep the earlier version that reuses all adult controls ------------
cpm <- normalize(.5)
all_controls <- select_libraries(meta,"ac","adult",genotype="ctrl")
strata_all <- expression_decile(log2(rowMeans(cpm[eligible,all_controls])))
observed <- data.table(q=strata_all,ub=genotype_effect(cpm,meta,ub)[eligible],
                        ac=genotype_effect(cpm,meta,ac)[eligible])
reused <- observed[,.(ub=mean(ub),ac=mean(ac)),by=q]
version <- rbind(curve[,.(q,ub=ub_mol,ac=ac_mol,version=sprintf("panelD_heldout_pc%.1f",pc))],
          curve[pc==.5,.(q,ub=ub_depth,ac=ac_depth,version="panelD_heldout_ratio_of_sums")],
          reused[,.(q,ub,ac,version="level_strata_style_not_heldout")])
levels <- historical[stratifier=="ctrl_ac_level",.(ub_eff_heldout=mean(ub_eff_heldout),ac_eff=mean(ac_eff)),by=q]
setorder(levels,q)
write_precise(version,file.path(out,"panel_D_variants.tsv"))
write_precise(levels,file.path(out,"ac_level_check.tsv"))

# 92d.4  Compare ratios of sums on exactly the same selected centers --------
p12_ub <- select_libraries(meta,"ub","P12")
p12_ac <- select_libraries(meta,"ac","P12")
offsets <- c(.1,.5,2)
young <- lapply(offsets,function(pc) {
    u <- normalize(pc)
    list(ub=genotype_effect(u,meta,p12_ub),ac=genotype_effect(u,meta,p12_ac))
})
use <- splits[group %in% c("canonical_ubUp_acDown","neither")]
details <- rbindlist(lapply(seq_len(nrow(use)),function(i) {
    r <- use[i]
    su <- strsplit(r$ub_sel,"|",fixed=TRUE)[[1]]
    sa <- strsplit(r$ac_sel,"|",fixed=TRUE)[[1]]
    held_ub <- setdiff(ub,select_libraries(meta,"ub","adult",su))
    held_ac <- setdiff(ac,select_libraries(meta,"ac","adult",sa))
    m <- which(members$membership[,r$split]==match(r$group,members$labels))
    stopifnot(length(m)==r$n)
    row <- data.table(split=r$split,group=ifelse(r$group=="neither","neither","canonical"),n=length(m),
        adult_ub_held_mol=r$adult_ub_heldout,adult_ac_held_mol=r$adult_ac_heldout,
        adult_ub_held_ros=pooled_effect(held_ub,m,TRUE),adult_ac_held_ros=pooled_effect(held_ac,m,TRUE),
        p12_ub_ros=pooled_effect(p12_ub,m,TRUE),p12_ac_ros=pooled_effect(p12_ac,m,TRUE),
        dev_ub_sel=mean(normal_development(cpm,meta,"ub",su)[m]),
        dev_ac_sel=mean(normal_development(cpm,meta,"ac",sa)[m]))
    for (j in seq_along(offsets)) for (mark in c("ub","ac")) {
        name <- sprintf("p12_%s_mol_pc%.1f",mark,offsets[j])
        set(row,j=name,value=mean(young[[j]][[mark]][m]))
    }
    row
}))
summary <- details[,lapply(.SD,mean),by=group,.SDcols=setdiff(names(details),c("group","split"))]
ratios <- summary[group=="canonical",.(mol_ub=p12_ub_mol_pc0.5/adult_ub_held_mol,
   ros_ub=p12_ub_ros/adult_ub_held_ros,mol_ac=p12_ac_mol_pc0.5/adult_ac_held_mol,
   ros_ac=p12_ac_ros/adult_ac_held_ros)]
print(ratios)
write_precise(details,file.path(out,"estimators_splits.tsv"))
write_precise(summary,file.path(out,"estimators_summary.tsv"))
write_precise(ratios,file.path(out,"estimators_ratios.tsv"))
cat("Saved agreement and sensitivity of both estimators in",out,"\n")
