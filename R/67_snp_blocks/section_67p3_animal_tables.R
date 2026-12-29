# 67_snp_blocks/section_67p3_animal_tables.R
# Does the verifier see the same carrier excess at 57 and 61 Mb after collapsing related libraries?
# Unit    One animal in an observed chr8 Mb, with two conventions for ambiguous calls.
# Inputs  67p2 library-level calls and original 67i carrier tests.
# Outputs 67_snp_blocks/regional/{first,s11,k6}/{chr8_carrier_tables,animal_choices}.tsv
#         and regional/confirmation.tsv.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67p3_animal_tables.R

source("shared/precision.R")
source("shared/formats.R")
source("67_snp_blocks/review_calls.R")
out <- Sys.getenv("SNP_REGIONAL_OUTPUT","67_snp_blocks/regional")
primary <- readRDS("67_snp_blocks/tables/tests.rds")
data.table::setDTthreads(1L)
target <- c(57L,61L)
all_mb <- 28:74

# 1. Pick the deepest *measured* library for each identified animal.
# A tie among linked samples must preserve the historical sort order.
# The tie and the chosen representative remain in the output.
k6 <- read.delim(file.path(out,"k6/window_calls.tsv.gz"))
example <- choose_library(subset(k6,chrom=="chr8" & mb==57L))
print(subset(example,!chosen | call!="B6" & genotype=="ctrl",
  select=c(lib,animal,genotype,nn,r,call,tied,chosen)))
print(test_library_choice(example))

# 2. Count a grey-zone result either as noncarrier or as excluded.
# Keep rows with no testable comparison in the table, with missing P.
confirmation <- list()
for (label in c("first","s11","k6")) {
  folder <- file.path(out,label)
  calls <- read.delim(file.path(folder,"window_calls.tsv.gz"))
  choices <- lapply(all_mb,function(i) choose_library(subset(calls,chrom=="chr8" & mb==i)))
  tests <- do.call(rbind,lapply(choices,test_library_choice))
  tests <- data.frame(mb=all_mb,tests)
  sampled <- do.call(rbind,choices)
  print(table(sampled$tied,sampled$chosen))
  print(subset(tests,mb %in% c(35,57,60,61,64,69),select=c(mb,mut_carrier,mut_B6,
        mut_ambig,ctrl_carrier,ctrl_B6,ctrl_ambig,fisher_p_ambig_as_noncarrier)))
  write_precise(tests,file.path(folder,"chr8_carrier_tables.tsv"))
  write_precise(sampled,file.path(folder,"animal_choices.tsv"))

  # 3. The stated target was each 2-by-2 cell within one animal.
  # Check the two original target windows and show others separately.
  # A smaller denominator can miss the count criterion even with
  # closely agreeing measured proportions.
  joint <- merge(tests,subset(primary,chrom=="chr8"),by="mb")
  diff <- with(joint,data.frame(mut_carrier=mut_carrier-mut_carriers,
    mut_other=mut_B6+mut_ambig-(n_mut-mut_carriers),ctrl_carrier=ctrl_carrier-ctrl_carriers,
    ctrl_other=ctrl_B6+ctrl_ambig-(n_ctrl-ctrl_carriers)))
  worst <- apply(abs(diff),1,max)
  confirmation[[label]] <- data.frame(version=label,mb=joint$mb,target=joint$mb %in% target,
    diff,largest_difference=worst,within_one=worst<=1L)
}
agreement <- do.call(rbind,confirmation)
print(subset(agreement,target))
write_precise(agreement,file.path(out,"confirmation.tsv"))
cat("Saved both treatment rules for ambiguous observations to",out,"\n")
