# Rscript verification/contacts/check_38v.R
# Every assignment and support count is tested exactly. Replacing
# weighted cumulative sums and centering changes rank products below
# the 2e-9 limit specified for the historical independent check.
source("verification/contacts/compare.R")
source("shared/formats.R")
base <- "38_gene_contacts/tables"
folder <- file.path(base,"synthesis")
archive <- "../investigations/gene_contacts/results"
review <- "verification/contacts/38_synthesis"
checks <- list()
triplets <- readRDS(file.path(folder,"control_coordinates.rds"))
d <- triplets$triplets
keys <- c("chrom","center","same","other","focal","partner")
original <- as.data.table(read_parquet(file.path(archive,"triples.parquet"),columns=keys))
checks$points <- check_columns(d,original,"control coordinates")
source <- as.data.table(read_parquet(file.path(archive,"grid.parquet"),columns=c("chrom","start","gene")))
for (arm in c("center","same","other")) {
    i <- triplets$index[,arm]
    stopifnot(identical(d$chrom,source$chrom[i]),all(5000*d[[arm]]==source$start[i]),
              all(source$gene[i]==if (arm=="other") d$partner else d$focal))
}
old <- readRDS(file.path(base,"repeat_choices/grid.rds"))
choices <- readRDS(file.path(folder,"control_sets.rds"))
historical <- as.data.table(read_parquet(file.path(review,"control_sets.parquet")))
checks$members <- check_columns(as.data.table(choices),historical,"all regenerated control assignments")
checks$controls <- check_columns(as.data.table(choices),as.data.table(old$masks[names(choices)]),
                                "direct ratio vs control margins")
stopifnot(all(fread(file.path(folder,"control_boundaries.tsv"))$ties==0L))
means <- fread(file.path(folder,"control_agreement.tsv"))[assignment=="pooled"]
checks$correlations <- check_columns(means,fread(file.path(review,"control_ranks.tsv")),
    "weighted ranks by direct summation",c("group","target"),tolerance=2e-9)
prior <- fread(file.path(archive,"repeat_grid.tsv"))
traits <- c("rho_same","rho_other","rho_gap","closer")
tab <- melt(means,id.vars=c("group","target","rows","genes"),measure.vars=traits,
    variable.name="stat",value.name="value",variable.factor=FALSE)
checks$prior <- check_columns(tab,prior[group %in% means$group & target %in% c("F","T") & stat %in% traits],
    "control means and support",c("group","target","stat"),names(tab),tolerance=2e-9,exact=c("rows","genes"))
ranks <- dcast(means, group~target,value.var="rho_gap")
ranks[, difference:=F-T]
setnames(ranks,"difference","F-T")
long <- melt(ranks,id.vars="group",variable.name="target",value.name="exact",variable.factor=FALSE)
checks$exact <- check_columns(long[!startsWith(group,"range")],fread(file.path(archive,"ranks_grid.tsv")),
    "earlier direct control reranking",c("group","target"),"exact",tolerance=2e-9)

# Compare all common-grid group masks, including entries excluded by
# the other genotype, before summarizing the remaining assignments.
masks <- readRDS(file.path(folder,"mutant_choices.rds"))
reference <- readRDS(file.path(base,"mutant_sets.rds"))
shared <- readRDS(file.path(base,"shared_grid.rds"))
checks$shared <- check_columns(shared,original[shared$id + 1L],"shared-grid positions")
stopifnot(nrow(shared)==310233L,uniqueN(shared$focal)==3390L)
for (key in names(masks)) {
    z <- masks[[key]]
    for (label in names(z$votes)) stopifnot(identical(shared$id[z$votes[[label]]],reference[[paste(key,label)]]))
    for (label in c("all_four","ctrl_both")) stopifnot(identical(z[[label]],reference[[paste(key,label)]]))
}
report <- fread(file.path(folder,"mutant_triples.tsv.gz"))
stopifnot(identical(report$id,reference[["other_1.5 all_four"]]))
direct <- fread(file.path(folder,"mutant_agreement.tsv"))
decisions <- fread(file.path(archive,"mutant_directions.tsv"))[
    assignment=="ctrl_both" & startsWith(condition,"other") & startsWith(measured,"mut")]
checks$votes <- check_columns(direct,decisions,"mutant directions under the control restriction",
    c("condition","measured"),names(direct),tolerance=1e-10,exact=c("triples","genes","same_direction_rows"))
omitted <- fread(file.path(folder,"mutant_omissions.tsv"))
reconstructed <- dcast(omitted,cutoff+target~omit,value.var="rho_gap")
setnames(reconstructed,as.character(0:19),paste0("omit",0:19))
checks$omits <- check_columns(reconstructed,fread(file.path(review,"mutant.tsv")),
    "all four groups after each chromosome omission",c("cutoff","target"),tolerance=2e-9)
estimates <- fread(file.path(folder,"mutant_ranks.tsv"))
old <- fread(file.path(archive,"mutant_response.tsv"))[group=="all_four" & startsWith(condition,"other") &
    target %in% c("F","T","F-T") & stat %in% traits]
gap <- old[stat=="rho_gap",.(condition,target,fixed=value,fixed_lo=lo,fixed_hi=hi)]
x <- merge(estimates,gap,by=c("condition","target"))
x[,endpoint_shift:=pmax(abs(lo-fixed_lo),abs(hi-fixed_hi))]
x[,decision_changed:=(lo>0 | hi<0)!=(fixed_lo>0 | fixed_hi<0)]
write_precise(x,"verification/contacts/38v_omission_change.tsv")
print(x[,.(condition,target,rho_gap,lo,hi,fixed_lo,fixed_hi,decision_changed)])
long <- melt(estimates,id.vars=c("condition","target","rows","genes"),measure.vars=traits,
         variable.name="stat",variable.factor=FALSE,value.name="value")
checks$earlier <- check_columns(long[target!="F-T" | stat %in% c("rho_gap","closer")],old,
    "earlier genotype comparisons",c("condition","target","stat"),names(long),
    tolerance=2e-9,exact=c("rows","genes"))
# The brief prints the reranked interval for F minus T, despite taking
# the individual point estimates from the fixed-rank results.
message <- readLines("../synthesis/logs/shared.log")
found <- grep(" exact ranks ",message,value=TRUE)
r <- rbindlist(lapply(seq_along(found),function(i) {
    values <- gsub("np.float64\\(([^)]+)\\)","\\1",found[i])
    numbers <- scan(text=sub(".*\\[([^]]+)\\].*","\\1",values),sep=",",quiet=TRUE)
    data.table(condition=if(i<=3)"other_1.0" else "other_1.5",target=sub(" .*","",values),
               rho_gap=numbers[1],lo=numbers[2],hi=numbers[3])
}))
checks$log <- check_columns(estimates,r,"printed reranked intervals",
    c("condition","target"),tolerance=2e-9)
write_comparisons(checks,"38v.tsv")
