# 92_provenance/section_92c_timing_splits.R
# Does the P12 effect depend on half-depth, a fixed offset or selection dates?
# Unit  one adult-defined group in each of 36 date splits
# Inputs  92b2 count matrices and library assignments, 22g split definitions
# Outputs  92_provenance/tables/time/{splits,summary,ranges,offsets,
#          timing_changes,timing_ratios}.tsv and every site membership
# Working directory  research/R. Rscript 92_provenance/section_92c_timing_splits.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/temporal_effects.R")
out <- "92_provenance/tables/time"
recounts <- readRDS(file.path(out,"recounts.rds"))
choices <- data.table(method=c("half","half","fixed","pair_min","left_mate"),
          addition=c(.5,.25,.5,.5,.5),
          version=c("half","half_quarter","fixed","pair_min","full"))

# 92c.1  Fix all selections on adult libraries before reading P12 -----------
# The five categories use the original adult thresholds. Split positions
# come from all choices of two selecting ub dates and one or two ac dates.
adult <- recounts$half
meta <- adult$metadata
ub <- select_libraries(meta,"ub","adult")
ac <- select_libraries(meta,"ac","adult")
eligible <- rowSums(adult$counts[,ub])>=60 & rowSums(adult$counts[,ac])>=60
adult_cpm <- sweep(adult$counts+.5,2,meta$readable_total,"/")*1e6
u <- sort(unique(meta[mark=="ub" & age=="adult",date]))
a <- sort(unique(meta[mark=="ac" & age=="adult",date]))
train_ub <- combn(u,2L,simplify=FALSE)
train_ac <- c(combn(a,1L,simplify=FALSE),combn(a,2L,simplify=FALSE))
stopifnot(length(train_ub)==6,length(train_ac)==6)
print(train_ub[1])
print(train_ac[1])

# 92c.2  Change only the early measurement and its pseudocount -------------
# A half-pair offset of 0.25 approximates 0.5 at full depth. Development
# compares mean adult and P12 control CPM. Keep every adult control in the
# historical version and use just the withheld controls in the other one.
prepare <- function(i) {
    row <- choices[i]
    x <- recounts[[row$method]]
    lib <- x$metadata
    stopifnot(identical(lib$name,meta$name),identical(x$counts[,c(ub,ac)],adult$counts[,c(ub,ac)]))
    offset <- ifelse(lib$age=="adult",.5,row$addition)
    cpm <- sweep(sweep(x$counts,2,offset,"+"),2,lib$readable_total,"/")*1e6
    list(cpm=cpm,ub=genotype_effect(cpm,lib,select_libraries(lib,"ub","P12")),
         ac=genotype_effect(cpm,lib,select_libraries(lib,"ac","P12")))
}
data <- setNames(lapply(seq_len(nrow(choices)),prepare),choices$version)
members <- matrix(NA_integer_,nrow(adult$counts),36,dimnames=list(rownames(adult$counts),1:36))
labels <- c(group_names,"other","insufficient")
rows <- list()
i <- 0L
for (su in train_ub) for (sa in train_ac) {
    i <- i+1L
    for (version in names(data)) {
        x <- data[[version]]
        current <- split_elements(x$cpm,meta,eligible,su,sa,x$ub,x$ac)
        code <- match(current$groups,labels)
        if (version=="half") members[,i] <- code
        stopifnot(identical(members[,i],setNames(code,rownames(members))))
        z <- current$results
        setnames(z,c("ctrl_dev_ub","ctrl_dev_ac","all_dev_ub","all_dev_ac"),
                  c("held_ub","held_ac","ctrl_dev_ub","ctrl_dev_ac"))
        z[,`:=`(version=version,split=i)]
        rows[[length(rows)+1L]] <- z
    }
}
splits <- rbindlist(rows,fill=TRUE)
saveRDS(list(membership=members,labels=labels,choices=choices),
        file.path(out,"timing_memberships.rds"))
write_precise(splits,file.path(out,"splits.tsv"))
print(splits[split==1 & group=="canonical_ubUp_acDown"])

# 92c.3  Keep small groups visible, then summarize supported assignments ----
# Weight each split once if it has at least twenty assigned regions.
values <- c("n","adult_ub_heldout","adult_ac_heldout","p12_ub","p12_ac","ctrl_dev_ub","ctrl_dev_ac","held_ub","held_ac")
summary <- splits[n>=20,lapply(.SD,mean),by=.(version,group),.SDcols=values]
ranges <- splits[n>=20,{
    minimum <- setNames(lapply(.SD,min),paste0(names(.SD),"_min"))
    maximum <- setNames(lapply(.SD,max),paste0(names(.SD),"_max"))
    c(minimum,maximum)
},by=.(kind=version,group),.SDcols=values]
ratios <- summary[group %in% c("canonical_ubUp_acDown","neither"),{
    selected <- group=="canonical_ubUp_acDown"
    list(p12_fraction_ub=p12_ub[selected]/adult_ub_heldout[selected],
         p12_fraction_ac=p12_ac[selected]/adult_ac_heldout[selected],
         dev_diff_ub=ctrl_dev_ub[selected]-ctrl_dev_ub[!selected],
         dev_diff_ac=ctrl_dev_ac[selected]-ctrl_dev_ac[!selected])
},by=version]
change <- merge(summary[version=="half"],summary[version=="full"],by="group",suffixes=c("_half","_full"))
for (v in values) set(change,j=paste0("delta_",v),value=change[[paste0(v,"_full")]]-change[[paste0(v,"_half")]])
offsets <- summary[version %in% c("half","half_quarter","pair_min") &
                   group %in% c("canonical_ubUp_acDown","neither"),
            .(setting=fcase(version=="half","half_pc0.5",version=="half_quarter","half_pc0.25",default="full_pc0.5"),
              group=ifelse(group=="neither","neither","canonical"),
              dev_ub=ctrl_dev_ub,dev_ac=ctrl_dev_ac,p12_ub,p12_ac)]
print(offsets)
print(ratios)
write_precise(summary,file.path(out,"summary.tsv"))
write_precise(ranges,file.path(out,"ranges.tsv"))
write_precise(offsets,file.path(out,"offsets.tsv"))
write_precise(ratios,file.path(out,"timing_ratios.tsv"))
write_precise(change,file.path(out,"timing_changes.tsv"))
cat("Saved split-wise counts, means and timing sensitivities in",out,"\n")
