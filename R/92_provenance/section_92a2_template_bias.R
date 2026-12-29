# 92_provenance/section_92a2_template_bias.R
# Does the omitted half differ in span, strand or mapping quality?
# Unit  molecule group in a P12 library, with two historic chromosome probes
# Inputs  saved 92a records, 91b marked mates, 22d overlay and sample keys
# Outputs  92_provenance/tables/{half_*,validation_*,tlen_*,overlay_*}
# Working directory  research/R. Rscript 92_provenance/section_92a2_template_bias.R

source("91_alignment/paired_reads.R")
out <- "92_provenance/tables"
folder <- file.path(out,"templates")
registry <- fread(file.path(folder,"sources.tsv"))
files <- file.path(folder,paste0(registry$opus,".rds"))
names(files) <- registry$opus
records <- lapply(files,readRDS)
collect <- function(field) rbindlist(lapply(records,"[[",field))
fixed <- collect("all")
chrom19 <- collect("chr19")
ranks <- collect("ranked")
measured <- collect("measured")
checks <- rbindlist(lapply(records,"[[","checks"),idcol="library")

# 92a2.1  Compare the inferred and measured kept molecules ------------------
# The inferred rank within a coordinate tie can misassign orientation to
# individual molecules without changing a single outer coordinate.
assess <- merge(ranks,measured,by=c("library","set"),suffixes=c("_rank","_actual"),all=TRUE)
assess[,`:=`(delta_fwd=frac_fwd_r1_actual-frac_fwd_r1_rank,
             delta_q30=frac_q30_actual-frac_q30_rank)]
print(assess[,.(library,set,n_actual,delta_fwd,delta_q30)])
write_precise(checks,file.path(out,"validation_digests.tsv"))
write_precise(fixed,file.path(out,"validation_fixed.tsv"))
write_precise(chrom19,file.path(out,"validation_chr19.tsv"))
write_precise(collect("agreement"),file.path(out,"half_pairs.tsv"))
write_precise(ranks,file.path(out,"half_ranks.tsv"))
write_precise(measured,file.path(out,"half_direct.tsv"))
write_precise(assess,file.path(out,"half_bias.tsv"))

# 92a2.2  Repeat the chromosome 19 tests with explicit span groups ---------
# The earlier rank table puts 250 bp in the longer group. This probe
# keeps exactly 250 in the middle group, matching its separate definition.
test <- c("H3K27acEarlyCtrl1","RING1B_260810_2_mut")
bins <- rbindlist(lapply(test,function(id) {
    d <- as.data.table(read_parquet(paired_path(id),c("ch","span","tlen_pos","equal_start","mq1")))[ch==19L]
    d[,.(library=id,n=.N,meanspan=mean(span),eqpos=sum(equal_start),diffpos=sum(!equal_start),
          lt120=sum(span<120),length120to250=sum(span>=120 & span<=250),gt250=sum(span>250),
          q30=sum(mq1>=30),qlt30=sum(mq1<30)),by=.(direction=ifelse(tlen_pos==1L,"pos","neg"))]
}))
print(bins)
small <- as.data.table(read_parquet(paired_path("P12ub_mut4"),c("ch","span","tlen_pos")))[ch<=3L]
signs <- small[,.(positive=sum(tlen_pos==1L),negative=sum(tlen_pos==0L & span>0),zero=sum(span==0))]
write_precise(bins,file.path(out,"tlen_chr19.tsv"))
write_precise(signs,file.path(out,"tlen_three.tsv"))

# 92a2.3  A peak can touch a region removed from readable denominators -------
# Relate the number of overlay fragments in unreadable bins to the
# unfiltered overlay count for the historical public comparison.
x <- fread("22_ubiquitin/tables/class_overlay_counts.tsv.gz")
lab <- fread("22_ubiquitin/tables/library_key.tsv")
x[lab,on="library",`:=`(genotype=i.genotype,name=i.name)]
p <- x[grepl("^H2AK119ubLate",name) & ovl %in% c("up","down"),
       .(unreadable=sum(n[cls=="unreadable"]),total=sum(n)),by=.(ovl,genotype)]
p[,fraction:=unreadable/total]
print(p)
write_precise(p,file.path(out,"overlay_unreadable.tsv"))
cat("Saved direct and inferred retention criteria in",out,"\n")
