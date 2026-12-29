# 92_provenance/section_92e2_matched_classes.R
# How much do the matched class contrasts depend on full pairs and PC1 support?
# Unit  collection date or RING1B pair within compartment and distance strata
# Inputs  22f original and corrected nonempty cells, new 92e mask counts
# Outputs  92_provenance/tables/compartment/{matched_*,comparison_*,cre_*}
# Working directory  research/R. Rscript 92_provenance/section_92e2_matched_classes.R

source("92_provenance/mask_counts.R")
root <- "22_ubiquitin/tables"
out <- "92_provenance/tables/compartment"
labs <- fread(file.path(out,"registry.tsv"),colClasses=list(character=c("date","unit")))
files <- file.path(out,"per_library",paste0(labs$name,".rds"))
names(files) <- labs$name
records <- lapply(files,readRDS)
area <- fread(file.path(out,"territory.tsv"))
area_cre <- fread(file.path(out,"cre_territory.tsv"))
key <- c("focal","pc","mark","age")

# 92e2.1  Attach the same sample, genotype and pairing information ----------
# PC1 is measured at both ages. The matched calculation always uses the
# adult score. Keep P13 mappings for an independent count-level comparison.
attach_samples <- function(field) {
    values <- rbindlist(lapply(records,"[[",field),idcol="name")
    values[labs,on="name",`:=`(genotype=i.genotype,unit=i.unit,age=i.stage,mark=i.mark)]
    stopifnot(!anyNA(values$unit))
    values
}
clean <- attach_samples("clean")[mark!="ac"]
variants <- attach_samples("cells")
cre <- attach_samples("cre_cells")
read_original <- function(path) {
    files <- list.files(path,"^counts_.*[.]tsv[.]gz$",full.names=TRUE)
    rbindlist(lapply(files,fread,colClasses=list(character="unit")))
}
old <- read_original(file.path(root,"historical/compartment"))
fixed <- read_original(file.path(root,"compartment"))[mark %in% c("me3","ring1b","ub","ac")]
# Ensure both routes really count the same molecules under read-1 quality.
id <- c("name","cls","pcq","dist","n")
common <- fixed[name %in% variants$name & pc_ref=="adultPC1",..id]
if (!fsetequal(common,variants[version=="fixed",..id])) {
    print(head(fsetdiff(common,variants[version=="fixed",..id])))
    stop("Independent midpoint count differs from 22f")
}
write_precise(variants,file.path(out,"quality_counts.tsv.gz"))
write_precise(clean,file.path(out,"clean_counts.tsv.gz"))
write_precise(cre,file.path(out,"cre_cells.tsv.gz"))

# 92e2.2  Contrast domain and quiet within each cell before weighting --------
# Preserve the original case where a genotype contributes only those
# libraries with nonzero signal in the cell. The stricter test in 92e3
# requires both cell types in every contributing library.
evaluate <- function(counts,territory) {
    use <- counts[pc_ref=="adultPC1" & cls!="unreadable"]
    match_compartment(use,territory)
}
whole <- area[territory=="all"]
base <- evaluate(old,whole)
corrected <- evaluate(fixed,whole)
restricted <- evaluate(clean,area[territory=="clean"])
print(corrected$matches[mark=="ring1b" & focal=="me3_only"][1:5])
studies <- list(half=base,fixed=corrected,clean=restricted)
write_precise(rbindlist(lapply(studies,"[[","matches"),idcol="version"),
          file.path(out,"matched_cells.tsv.gz"))
summary <- rbindlist(lapply(studies,"[[","summary"),idcol="version")
write_precise(summary,file.path(out,"matched_summary.tsv"))
changes <- merge(base$summary,corrected$summary,by=key,suffixes=c("_orig","_fixed"))
changes[,delta_mean:=mean_fixed-mean_orig]
contrast <- merge(corrected$summary,restricted$summary,by=key,suffixes=c("_all","_clean"))
contrast[,delta:=mean_clean-mean_all]
print(changes[,.(max_delta=max(abs(delta_mean)),reversals=sum(sign(mean_fixed)!=sign(mean_orig))),by=.(age,mark)])
print(contrast[,.(max_delta=max(abs(delta)),sign_count_changes=sum(n_neg_all!=n_neg_clean)),by=.(age,mark)])
write_precise(changes,file.path(out,"comparison_pairs.tsv"))
write_precise(contrast,file.path(out,"comparison_clean.tsv"))

# 92e2.3  Exclude the three transgene intervals from both count and area -----
# This check used the original half-pair RING1B files and complete adult
# ub profiles. Remove bins from the denominator as well as the numerator.
mask_test <- function(remove) {
    d <- cre[cls!="unreadable" & (!remove | cre==0L)]
    a <- area_cre[!remove | cre==0L,.(bins=sum(bins)),by=.(cls,pcq,dist)]
    d[,total:=sum(n),by=name]
    q <- d[cls %in% c("quiet_inter","quiet_genic")]
    quantile <- unit_changes(q[pcq>=0L],"pcq","quiet_by_PC1q")$summary
    distance <- unit_changes(q,"dist","quiet_by_dist")$summary
    matched <- match_compartment(d,a)$summary[pc!="mid(q2)"]
    list(summary=rbind(quantile,distance,fill=TRUE),matched=matched)
}
masked <- list(with_cre=mask_test(FALSE),no_cre=mask_test(TRUE))
for (type in c("matched","summary")) {
    table <- rbindlist(lapply(masked,"[[",type),idcol="version")
    write_precise(table,file.path(out,paste0("cre_",type,".tsv")))
}
where <- area_cre[cls %in% c("quiet_inter","quiet_genic"),
        .(quiet_mb=sum(bins)*50/1e6,far_mb=sum(bins[dist==">500kb"])*50/1e6,
           B_mb=sum(bins[pcq %in% 0:1])*50/1e6),by=cre]
print(where)
write_precise(where,file.path(out,"cre_area_summary.tsv"))
cat("Saved matched class and mask comparisons in",out,"\n")
