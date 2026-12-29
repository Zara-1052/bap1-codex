# 29_sides/section_29s05_template_panels.R
# How many H3K27me3 fragments map to each flank at P12 and in adults?
# Unit    one locus, flank, fragment definition and library
# Inputs  29c12 side counts and depth by library, 29s01 roster
# Outputs 29_sides/tables/ template CPM arrays for five length or duplicate definitions and library key
# From research/R in mariner_env run
# Rscript 29_sides/section_29s05_template_panels.R

library(data.table)
setDTthreads(1L)
source("29_sides/oriented_me3.R")
out <- side_root
input <- "29_coding/tables"
d <- side_key()
ages <- c(P12="early",adult="adult")
modes <- setdiff(side_modes,"plot")

# 29s05.1  Confirm control, mutant and replicate order within each age ----
info <- counts <- list()
for (age in names(ages)) {
  prefix <- file.path(input,paste0("side_",ages[[age]]))
  depth <- fread(paste0(prefix,"_depth.tsv"))
  y <- fread(paste0(prefix,"_counts.tsv.gz"))
  stopifnot(identical(depth$condition,rep(c("ctrl","mut"),each=4L)),
            all(depth$rep==rep(1:4,2L)),identical(y$landmark,d$landmark))
  info[[age]] <- depth
  counts[[age]] <- y
}
libraries <- rbindlist(info,idcol="age")
print(libraries[,.(age,key,condition,rep,map30,unique)])
write_precise(libraries,file.path(out,"side_templates.tsv"))

# 29s05.2  Normalize by whole-library depth under the same fragment rule ----
# Each numerator is the count assigned to that whole side. A common
# width cancels in a side ratio. For differences of logs add 0.25 CPM
# to a side before log2. Keep the raw counts in the 29c12 tables.
for (mode in modes) {
  panels <- list()
  for (band in bands) for (side in directions) {
    by_age <- list()
    for (age in names(ages)) {
      fields <- paste(mode,band,side,info[[age]]$key,sep="_")
      y <- as.matrix(counts[[age]][,..fields])
      total <- info[[age]][[mode]]
      stopifnot(all(total>0),all(y>=0))
      by_age[[age]] <- sweep(y*1e6,2L,total,"/")
    }
    panel <- cbind(by_age$P12,by_age$adult)
    colnames(panel) <- libraries$key
    panels[[band]][[side]] <- panel
  }
  saveRDS(list(landmark=d$landmark,ids=libraries$key,values=panels,pseudo=.25),
          file.path(out,paste0(mode,".rds")))
  cat(mode,d$landmark[1L],"P12 control 1 outer left and right CPM",
      panels$outer$left[1,1],panels$outer$right[1,1],"\n")
}
cat("Saved",length(modes),"paired template panels in",out,"\n")
