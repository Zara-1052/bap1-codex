# 15_cell_identity/historical/section_15o_barcode_keys.R
# Why did two early attempts fail to map barcode labels to the author table?
# Unit    One nuclear barcode or one library containing these barcodes.
# Inputs  15d retained GEO labels, author metadata and observed grouping.
# Outputs 15_cell_identity/historical/{prefixes,barcode_rules,library_names}.tsv.
# From research/R in cleave run   Rscript 15_cell_identity/historical/section_15o_barcode_keys.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "15_cell_identity/historical"
labels <- readRDS("15_cell_identity/inputs/atlas_labels.rds")
file <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/cell_identity/cluster_metadata.csv")
author <- data.table::fread(file,select=1L,data.table=FALSE,nThread=1L)[[1]]
geo <- labels$barcodes
stopifnot(length(geo)==length(author),!anyDuplicated(geo),!anyDuplicated(author))

# 1. Direct name equality fails. Compare the part after the first
# underscore in the actual column order before assuming any mapping.
changed <- geo!=author
print(head(data.frame(geo=geo[changed],author=author[changed])))
suffix <- sub("^[^_]+_","",geo)==sub("^[^_]+_","",author)
if (any(!suffix)) stop("Different donor or barcode at column ",which(!suffix)[1])

# 2. A region name is coarser than a library. Show every region
# appearing with several opposite labels. A one-to-one check on
# just these prefixes fails even though donor and barcode all match.
prefixes <- data.frame(geo=sub("_.*$","",geo),author=sub("_.*$","",author)) %>%
   count(geo,author,name="n") %>% add_count(geo,name="to_author") %>%
   add_count(author,name="to_geo")
print(filter(prefixes,to_author>1 | to_geo>1))
print(filter(prefixes,geo!=author))
write_precise(prefixes,file.path(out,"prefixes.tsv"))

# 3. Preserve the donor in each library name and remove only the
# final cell ID. This is the key used to interpret all retained groups.
libraries <- data.frame(geo=sub("_[^_]+$","",geo),author=sub("_[^_]+$","",author)) %>%
     count(geo,author,name="n")
bijection <- function(d) !anyDuplicated(d$geo) && !anyDuplicated(d$author)
rules <- data.frame(nuclei=length(geo),equal_as_sets=setequal(geo,author),
          changed=sum(changed),suffix_mismatch=sum(!suffix),region_pairs=nrow(prefixes),
          unique_region_map=bijection(prefixes),libraries=nrow(libraries),
          unique_library_map=bijection(libraries),renamed_libraries=sum(libraries$geo!=libraries$author))
print(rules)
write_precise(libraries,file.path(out,"library_names.tsv"))
write_precise(rules,file.path(out,"barcode_rules.tsv"))
cat("Saved the historical and donor-aware barcode rules in",out,"\n")
