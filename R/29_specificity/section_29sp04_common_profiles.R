# 29_specificity/section_29sp04_common_profiles.R
# How much signal do the laboratory and reference assays have over each identical 4 kb window?
# Unit    four complete mm10 tiles per laboratory or public track
# Inputs  29sp03 windows, 03b genome tiles, 29f01–02 sample keys and public 1 kb profiles
# Outputs 29_specificity/tables/ public_windows.rds, laas_windows.rds and public_profile_sources.tsv
# From research/R in mariner_env run
# Rscript 29_specificity/section_29sp04_common_profiles.R

library(data.table)
setDTthreads(1L)
source("29_specificity/grid_profiles.R")
out <- specific_root
positions <- fread(file.path(out,"common_positions.tsv.gz"))
ip <- fread(file.path(public_root,"matlik_manifest.tsv"))[age %in% c("P7","P21")]
additional <- fread(file.path(public_root,"laas_manifest.tsv"))
stopifnot(nrow(ip)==18L,nrow(additional)==16L,all(positions$end-positions$start==4000L))

# 29sp04.1  Average each set of four laboratory tiles once ----
# Stored track heights and their local means were both single
# precision. Require exact matches at the outside BED boundaries.
parts <- list()
for (chr in autos) {
  rows <- which(positions$chrom==chr)
  tile <- as.data.table(read_tiles(chr))
  j <- positions$start[rows]%/%1000L+1L
  stopifnot(all(tile$start[j]==positions$start[rows]),all(tile$end[j+3L]==positions$end[rows]))
  values <- as.matrix(tile[,..names_all])
  y <- mean_four(values[j,],values[j+1L,],values[j+2L,],values[j+3L,])
  stopifnot(all(is.finite(y)),min(y)>=0)
  parts[[chr]] <- cbind(index=rows,as.data.table(y))
}
local <- rbindlist(parts)[order(index)]
stopifnot(identical(local$index,seq_len(nrow(positions))))
laboratory <- cbind(positions,local[,!"index"])
print(laboratory[quiet==TRUE,c("landmark","chrom","start",names_all[1:2]),with=FALSE][1:3])

# 29sp04.2  Preserve each public input and IP as a separate measurement ----
# Divide by that profile's original genome-wide autosomal tile
# mean. The shared input of Mätlik IPs 1 and 2 is measured once.
matlik <- add_public(laboratory,ip$gsm)
saveRDS(matlik,file.path(out,"public_windows.rds"))
profiles <- add_public(matlik,additional$gsm)
saveRDS(profiles,file.path(out,"laas_windows.rds"))
source <- tiles[match(c(ip$gsm,additional$gsm),gsm),.(study,gsm,age,role,mark,original,mean,product_sha)]
write_precise(source,file.path(out,"public_profile_sources.tsv"))
cat("Saved",nrow(profiles),"windows and",nrow(source),"public profile assignments in",out,"\n")
