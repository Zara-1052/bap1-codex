# From research/R after replay_67_donors.py   Rscript verification/rna/check_67h3.R
source("verification/rna/snp_checks.R")
source("shared/formats.R")
source("67_snp_blocks/ancestry_models.R")
out <- "67_snp_blocks/earlier"
replay <- "verification/rna/iterations/67_donors_v2"
panel <- read.delim("67_snp_blocks/mgp_files.tsv")
bits <- setNames(bitwShiftL(1L,seq_len(nrow(panel))-1L),panel$strain)
used <- bits[!names(bits) %in% c("C57BL_6NJ","C57BL_10J")]
inputs <- read_npz(file.path(replay,"design.npz"))
observed <- donor_design(as.integer(inputs$mask),used)
roster <- read67("donor_models.tsv",out)
stopifnot(identical(inputs$labels,roster$hypothesis),identical(colnames(observed$dosage),roster$hypothesis),
          identical(dim(inputs$values),dim(observed$dosage)))
test <- compare_sheet(data.frame(value=as.vector(observed$dosage)),data.frame(value=as.vector(inputs$values)),
                      "all theoretical masks",atol=0,rtol=0)
records <- read67("counts.tsv",replay)
records$measured <- as.logical(records$measured)
stopifnot(!anyNA(records$measured))
actual <- compare_sheet(read67("donor_choices.tsv",out),records,
                        "reported donor labels",key=c("state","measured"))
write_checks(rbind(test,actual),"verification/rna/67h3.tsv")
