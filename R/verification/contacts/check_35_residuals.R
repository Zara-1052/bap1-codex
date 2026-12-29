# Rscript verification/contacts/check_35_residuals.R
# The chromosome-level comparisons in 35e3 and 35f are complemented here
# by every unrounded individual input and residual before any pair is
# weighted. Missingness, model order and all position keys are exact.
# Continue to require 1e-10 absolute on model predictions and residuals.
source("verification/contacts/partner_source.R")
rna_models <- definitions("partner_covariance.py","^def measures[(]","^def pairs[(]")
chromatin_models <- definitions("partner_chromatin.py","^def panels[(]","^def estimates[(]")
# Return the original model terms as well, without changing the calculations.
rna_models <- sub("    return cases","    return cases,baseline",rna_models,fixed=TRUE)
chromatin_models <- sub("    return out","    return out,recipe",chromatin_models,fixed=TRUE)
read_only(c(source_base,"LABELS=['fraction','total','mc','hmc']",
    definitions("partner_choice.py","^def methylation_data","^def append_rna"),
    rna_models,chromatin_models,
    "base35=inputs()","context35=pd.read_parquet(CACHE/'context25.parquet',use_threads=False)",
    "keys35=['chrom','start','end']",
    "assert base35[keys35].equals(context35[keys35])",
    "source_keys=base35[keys35]","cov35,terms_cov=measures(base35)",
    "ch35,terms_ch=panels(context35)",
    "cov_arrays={'/'.join(parts):a for parts,a in cov35.items()}",
    "ch_arrays={'/'.join(parts):a for parts,a in ch35.items()}"))
# 35e2 saved paired residuals directly. Re-evaluate the measurement
# portion of 35f up to the first file write to obtain its full matrices.
covariance <- readRDS(file.path(input,"residuals.rds"))
program <- r_source("section_35f_histone_and_ch.R")
before_save <- program[seq_len(grep("^saveRDS",program)[1]-1L)]
stopifnot(!any(grepl("write|saveRDS|fwrite|ggsave",before_save)))
eval(parse(text=before_save))
terms_equal(covariance$models,from_python("terms_cov"))
terms_equal(models,from_python("terms_ch"))
checks <- list(
    first=check_columns(covariance$keys,from_python("source_keys"),"DNA residual rows"),
    second=check_columns(d,from_python("source_keys"),"chromatin residual rows"))
compare_branch <- function(observed,archive,label) {
    results <- list()
    for (group in names(observed)) for (measure in names(observed[[group]])) {
        name <- paste(group,measure,sep="/")
        a <- observed[[group]][[measure]]
        b <- archive[[name]]
        stopifnot(identical(dim(a),dim(b)),ncol(a)==2L)
        # Retain paired coordinate order and check both libraries, with
        # no conversion of absent outcomes to zero.
        results[[name]] <- check_columns(unname(a),unname(b),paste(label,name),tolerance=1e-10)
    }
    stopifnot(setequal(names(results),names(archive)))
    results
}
dna <- compare_branch(covariance$measurements,from_python("cov_arrays"),"35e2")
other <- compare_branch(signals,from_python("ch_arrays"),"35f")
stopifnot(length(dna)==19L,length(other)==27L)
write_comparisons(c(checks,dna,other),"35_residuals.tsv")
