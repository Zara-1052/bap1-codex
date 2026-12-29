# 29_methyl/section_29mr11_full_matrix.R
# Which missing measurements and library axes must a new weighting analysis preserve?
# Unit    one feature of the full input matrix, one array dimension or one assay column
# Inputs  29l3 rebalance tables and keys, 29l5 response profiles
# Outputs 29_methyl/tables/ input_fields.tsv, input_arrays.tsv and response_order.tsv
# From research/R in mariner_env run
# Rscript 29_methyl/section_29mr11_full_matrix.R

library(data.table)
setDTthreads(1L)
source("29_methyl/four_arms.R")
out <- methyl_root
root <- "29_polycomb/tables/rebalance"
sites <- readRDS(file.path(root,"d.rds"))
follow <- readRDS(file.path(root,"follow.rds"))
arrays <- readRDS(file.path(root,"arrays.rds"))
profiles <- readRDS("29_polycomb/tables/connected/methyl_readouts.rds")
samples <- fread(file.path(root,"libraries.tsv"))
fixed <- fread(file.path(root,"keys.tsv"),dec=".")
stopifnot(identical(sites$landmark,fixed$landmark),identical(profiles$landmark,fixed$landmark),
          identical(sites$chrom,arrays$chrom),all(sites$center==arrays$center))

# 29mr11.1  Missing annotations stay missing after the joins ----
# The historical call had three states including missing. A
# false value is an assayed site without that classification.
fields <- data.table(column=seq_along(sites),field=names(sites),
          storage=vapply(sites,typeof,""),missing=vapply(sites,function(x)sum(is.na(x)),1L))
print(fields[missing>0L])
print(table(sites$historic_gain,useNA="always"))
print(sites[1:5,.(landmark,chrom,center)])
print(names(follow))
write_precise(fields,file.path(out,"input_fields.tsv"))

# 29mr11.2  Follow the order from the individual library to the matrix ----
# The second axis separates genotype, and the last axis
# enumerates preparations within genotype. The original stored
# zero-based indices correspond to the R indices minus one.
dimensions <- function(x) paste(dim(x),collapse=" x ")
shapes <- data.table(name=c("sites","m","k","follow"),
       shape=vapply(list(sites,arrays$m,arrays$k,follow),dimensions,""))
print(shapes)
write_precise(shapes,file.path(out,"input_arrays.tsv"))
assays <- list()
for (label in c("early","adult")) {
  signal <- profiles$profiles[[paste0("map30_",label,"_ratio")]]
  full <- arrays[[paste0(label,"_cpm")]]
  ordered <- samples[assay==label]
  stopifnot(identical(signal$meta$key,ordered$key),all(ordered$group_index==rep(0:1,each=4L)),
      all(ordered$sample_index==rep(0:3,2L)),all(signal$values==cbind(full[,1L,],full[,2L,])))
  assays[[label]] <- ordered[,.(assay,key,condition,rep,group_index,sample_index)]
}
print(rbindlist(assays))
write_precise(rbindlist(assays),file.path(out,"response_order.tsv"))
cat("Saved field, shape and library checks in",out,"\n")
