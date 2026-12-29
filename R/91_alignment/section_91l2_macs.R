# 91_alignment/section_91l2_macs.R
# Which peak definition reproduces the adult MeCP2-GST laboratory files?
# Unit  BEDPE fragment or reported peak in two 250917 libraries
# Inputs  91b joint mate scores and the original MACS2 executable
# Outputs  91_alignment/tables/recall/{library}_{setting}_{caller}.rds
# Working directory  research/R. Rscript 91_alignment/section_91l2_macs.R

source("91_alignment/macs.R")
libraries <- c("MeCP2adult_S1ctrl1","MeCP2adult_S2mut1")
settings <- c("F0","Q10","D")
callers <- c("macs2","macs2q0.1","macs2broad")
focus <- Sys.getenv("AUDIT_MACS_IDS","")
system2(macs,"--version")

# 91l2.1  Use complete molecule coordinates ------------------------------
# The all-quality comparison includes repeated molecules. Q10 requires
# both mates to have MAPQ >=10. D collapses identical outer coordinates.
# All three ignore chrM and unplaced contigs in this BEDPE comparison.
if (nzchar(focus)) libraries <- intersect(libraries,strsplit(focus,",",fixed=TRUE)[[1]])
stopifnot(length(libraries)>0L)
bed <- file.path(tempdir(),"measured_pairs.bedpe")
for (id in libraries) {
    observed <- read_templates(id)
    for (setting in settings) {
        chosen <- choose_templates(observed,setting)
        cat(id,setting,nrow(chosen),"fragments\n")
        print(head(chosen))
        write_bedpe(chosen,bed)
        # 91l2.2  Keep both early narrow calls and the laboratory broad fit.
        # Narrow q=0.1 and --broad-cutoff 0.1 have different meanings.
        for (mode in callers) {
            tag <- paste(id,setting,mode,sep="_")
            summary <- call_macs(bed,tag,mode)
            stopifnot(summary$fragments==nrow(chosen))
        }
        invisible(gc(FALSE))
    }
}
cat("Saved MACS2 fits under",peak_dir,"\n")
