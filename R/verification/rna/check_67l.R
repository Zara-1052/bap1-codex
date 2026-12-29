# From research/R after replay_67_summary.py   Rscript verification/rna/check_67l.R
source("verification/rna/snp_checks.R")
source("shared/formats.R")
replay <- "verification/rna/iterations/67_summary"
checks <- list()
data.table::setDTthreads(1L)
for (name in c("focus_chr8_chr14.tsv","gene_family_windows.tsv","nonB6_extent_by_library.tsv",
               "ub_map_vs_dosage.tsv")) {
  x <- read67(name)
  y <- read67(name,replay)
  precision <- switch(name,"nonB6_extent_by_library.tsv"=NULL,"ub_map_vs_dosage.tsv"=4L,3L)
  checks[[name]] <- release67(name,x,digits=precision)
  checks[[paste(name,"raw")]] <- compare_sheet(x,y,paste(name,"full"),atol=1e-12,rtol=1e-12)
}

# Retrieve the exact plotted order, widths and transformed raster.
figure <- file.path(replay,"image")
offset <- read67("chromosome_offsets.tsv")
expected <- read67("chromosomes.tsv",figure)
checks$offsets <- compare_sheet(offset[names(expected)],expected,"plotted widths")
stopifnot(identical(offset$mid,offset$first+offset$length/2),
          identical(offset$marker[!is.na(offset$marker)],c(49.7,31.25)))
order <- read67("dosage_order.tsv")
checks$order <- compare_sheet(order["lib"],read67("order.tsv",figure),"plotted library order")
raster <- read67("dosage_image.tsv.gz")
matrix <- read_npy(file.path(figure,"dose.npy"))
stopifnot(nrow(matrix)==nrow(order),ncol(matrix)==sum(offset$length),
          all(raster$lib==order$lib[raster$row]),!anyDuplicated(raster[c("lib","x")]))
checks$image <- compare_sheet(raster["dose"],data.frame(dose=matrix[cbind(raster$row,raster$x+1L)]),
                              "all heatmap cells",atol=0,rtol=0)
print(with(raster,table(present,dose,useNA="always")))
map <- subset(read67("ub_map_members.tsv"),both)
y <- read67("joined.tsv",replay)
checks$map <- compare_sheet(map[names(y)],y,"map and dosage",key=c("chrom","mb"),atol=1e-12,rtol=1e-12)

# The historic block table aggregated full-precision windows before
# its four-digit export. Compare that route first. Quantify the
# difference when starting instead from the rounded windows in 67g2.
q <- read67("block_quantiles.tsv")
for (s in c("hom","het")) {
  y <- read67(paste0("quantiles_",s,".tsv"),replay)
  x <- subset(q,version=="released_blocks" & state==s)
  checks[[s]] <- compare_sheet(x[names(y)],y,paste(s,"quantiles"))
}
merged <- merge(subset(q,version=="rounded_windows"),subset(q,version=="released_blocks"),
  by=c("state","prob"),suffixes=c("_from_windows","_from_blocks"))
merged$alt_difference <- merged$alt_from_windows-merged$alt_from_blocks
merged$off_difference <- merged$off_from_windows-merged$off_from_blocks
stopifnot(all(merged$blocks_from_windows==merged$blocks_from_blocks))
print(merged[c("state","prob","alt_difference","off_difference")])
write_precise(merged,"verification/rna/67l_rounding.tsv")
lines <- readLines(file.path(reference67,"readme_stats.txt"))
summary <- read67("extent_summary.tsv")
actual <- with(summary,sprintf("[1] %s: n=%d non-B6 Mb median %.0f range %d-%d; hom Mb median %.0f; measured Mb median %.0f",
   group,n,median_nonB6,min,max,median_hom,median_measured))
stopifnot(setequal(actual,lines[startsWith(lines,"[1]")]))
d <- subset(read67("donor_counts.tsv"),version=="rounded_windows")
counts <- paste0(d$donor[1:12],":",d$blocks[1:12],collapse="; ")
stopifnot(endsWith(lines[startsWith(lines,"[2] main")],counts))
matches <- read67("identity_summary.tsv")
bad <- subset(matches,!metadata_compatible)
tag <- sprintf("[7] genetic matches: %d; across genotype labels: %d; across collection dates (same genotype): %d -> %s",
  nrow(matches),sum(matches$cross_genotype),nrow(bad),paste0(bad$lib1,"~",bad$lib2,collapse=", "))
stopifnot(identical(tag,lines[startsWith(lines,"[7]")]))
non <- read67("mutant_noncarriers.tsv")
for (i in which(non$mb %in% c(49,50,57,61,64,68))) {
  text <- sprintf("[8] chr8:%d mutant non-carriers: ['%s']; unmeasured mutants %d",
    non$mb[i],gsub(";","', '",non$noncarriers[i],fixed=TRUE),non$missing[i])
  if (!text %in% lines) stop(text)
}
examples <- read67("chr8_cases.tsv")
test <- examples[c(1,2,3,6,9),]
quick <- readLines(file.path(audit,"verify/logs/quick_checks.log"))
p <- as.numeric(sub(".*= ","",grep("fisher chr8",quick,value=TRUE)))
checks$fisher <- compare_sheet(display67(test["p"],3L),data.frame(p),"five Fisher checks",atol=0,rtol=0)
write_checks(do.call(rbind,checks),"verification/rna/67l.tsv")
