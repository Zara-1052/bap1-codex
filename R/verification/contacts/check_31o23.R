# Rscript verification/contacts/check_31o23.R
# Sizes helped identify 31o2 and are not an independent validation
# of that filter. The 15 later overlap counts, July masked-query warning
# and independent coordinate checks were not used in the reconstruction.
source("verification/contacts/compare.R")
folder <- "31_panels/historical"
out <- file.path(folder,"reconstructed")
base <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"workdir/overlap/runs")
july <- file.path(base,"260720_Fig1_HM_in_structure")
october <- file.path(base,"261026_loops_diffhic3x3")
retained <- fread(file.path(july,"MANIFEST_beds.tsv"))[startsWith(set,"TAD_")]
d <- fread(file.path(out,"domains.tsv.gz"))
p <- fread(file.path(out,"intersections.tsv.gz"))
used <- d[keep==TRUE]
merged <- fread(file.path(out,"merged.tsv"))
inventory <- used[,.(n=.N,bp=sum(end-start)),by=.(set=paste0("TAD_",category))]
inventory <- rbind(inventory,merged[,.(set="TAD_all",n=.N,bp=sum(end-start))])
checks <- list()
checks$metadata <- check_columns(inventory,retained,"July size constraints","set",c("n","bp"))

# Recompute the coverage of each invariant domain by sorting endpoints
# and integrating the change in the union indicator. This also tests the
# treatment of double overlap in the separate GRanges implementation.
unite <- function(x) {
    edges <- sort(unique(c(x$start,x$end)))
    active <- cumsum(tabulate(match(x$start,edges),length(edges))-
                     tabulate(match(x$end,edges),length(edges)))
    sum(diff(edges)*head(active>0,-1))
}
union <- p[,.(covered=unite(.SD)),by=id]
invariant <- d[category=="invariant"]
recounted <- merge(invariant[,.(id,start,end)],union,by="id",all.x=TRUE)
recounted[is.na(covered),covered:=0]
recounted[,union_fraction:=covered/(end-start)]
recounted[,keep:=5*covered<(end-start)]
checks$coverage <- check_columns(invariant,recounted,"covered-base rule","id",c("union_fraction","keep"))
stopifnot(nrow(d)==4080L,all(sort(unique(d$chrom))==sort(paste0("chr",3:19))))
reference <- fread(file.path(Sys.getenv("REPOS","/data2/codex/repos"),
          "mariner_hi-c/tads/tad-pc-analysis/output/tad_analysis/late/tad_all_annotated.tsv"))
ref <- reference[chr1 %in% paste0("chr",1:19),.(id=TAD_name,chrom=chr1,start=start1,end=end1,
       category=fcase(adj_pvalue<.05 & Difference>=.1,"up",adj_pvalue<.05 & Difference<= -.1,"down",default="invariant"))]
checks$labels <- check_columns(d,ref,"older domain labels and coordinates","id")
log <- grep("larger than the universe",readLines(file.path(july,"run_fig1.log")),value=TRUE)
mask <- readRDS("31_panels/tables/panel_regions.rds")$mask
merged[,clean:=TRUE]
for(ch in unique(merged$chrom)) {
    a <- mask[chrom==ch]
    merged[chrom==ch,clean:=findInterval(end-1L,sort(a$start))==findInterval(start,sort(a$end))]
}
counts <- c(d[category=="invariant" & used==TRUE,.N],sum(merged$clean))
print(counts)
stopifnot(length(log)==1L,all(vapply(paste0("(",counts,")"),grepl,TRUE,x=log,fixed=TRUE)))

# October actual outputs, not recalculated from the size constraints.
labels <- fread(file.path(out,"overlap_tests.tsv"))
earlier <- labels[version=="earlier"]
observed <- copy(earlier)
observed[, `:=`(expected=round(expected,2),null_mean=round(null_mean,2),
                log2FE=round(log2FE,4),log2OR=round(log2OR,4),z=round(z,3))]
keys <- c("QuerySet","TargetSet")
for(family in unique(observed$group)) {
    old <- fread(file.path(october,family,paste0(family,"_combined_results.csv")))
    checks[[family]] <- check_columns(observed[group==family],old,family,keys,
       exact=setdiff(names(old),c("p_perm","padj")),tolerance=1e-12)
}
# The two 31o summary paths should also be identical at full precision.
former <- fread(file.path(folder,"october_from_counts.tsv"))
whole <- fread(file.path(folder,"october_whole_domains.tsv"))
checks$initial <- check_columns(earlier,former[,!"supplied"],"earlier count replay",c("group",keys))
checks$whole <- check_columns(labels[version=="whole"],whole,"whole-domain replay",c("group",keys))
replaced <- fread(file.path(out,"replacement_effects.tsv"))
print(replaced[direction_change==TRUE | decision_change==TRUE])
stopifnot(sum(replaced$domain)==15L,nrow(replaced)==53L)
write_comparisons(checks,"31o23.tsv")
