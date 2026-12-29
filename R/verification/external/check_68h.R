# Rscript verification/external/check_68h.R
# Recover the original example using the stored NPZ files directly.
# Require exact position, depth, selection and orientation for each dyad.
source("68_nanopore/nano_inputs.R")
source("shared/formats.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
base <- file.path(work,"retained/nanopore")
observed <- readRDS(file.path(nano_tables,"chr14_members.rds"))
printed <- read.delim(file.path(nano_tables,"example_coverage.tsv"))
reference <- read_npz(file.path(base,"map/chr14.npz"))
stopifnot(all(observed$pos10==reference$pos10),all(observed$pos39==reference$pos39),
    all(observed$orientation==reference$strand),all(observed$visible==reference$visible))
all_depths <- do.call(cbind,lapply(nano_ids,function(sample) {
    old <- read_npz(file.path(base,sample,"chr14.npz"))
    stopifnot(all(old$fields[1:3]==c("H","M","C")),old$sample==sample)
    rowSums(old$counts[,,1:3],dims=2L)
}))
use <- reference$visible & rowSums(all_depths<5)==0
failed <- which(use!=observed$use | !rowSums(all_depths==observed$minimum) |
        rowSums(all_depths<observed$minimum)>0)
if(length(failed)) {print(observed[head(failed),]);stop("Depth or selection mismatch")}
reversed <- sum(use & reference$strand<0)
stopifnot(sum(use)==printed$usable,sum(reference$visible)==printed$visible,
    length(use)==printed$positions,reversed==printed$reversed)
write_precise(data.frame(checked=nrow(observed),changed=length(failed),
    depth5=sum(use),reversed),"verification/external/68h.tsv")
print(printed)
