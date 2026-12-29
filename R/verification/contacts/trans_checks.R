# Match each 100 kb run to its original log and dated source copies.
source("verification/contacts/compare.R")
source("39_trans/maps.R")
outside <- "../reviews/opus_audit/hic_outside_note"
f7 <- "../reviews/synthesis_contacts"
snap <- file.path(f7,"data/lab")
legacy <- file.path(hic_root,"paper/Figure7_ring1b/results/trans_v2")
source_root <- function(stage,version) {
    if (version == "matched") return(file.path(development,"fithic_trans_dm",stage))
    file.path(development,if (stage == "adult") "fithic_trans" else "fithic_trans_P13")
}
run_files <- function(name,version) {
    row <- samples[id == name]
    pre <- file.path(source_root(row$age,version),paste0(row$group,"_100"))
    folder <- paste0(pre,"_out")
    list(bias = paste0(pre,"_bias.gz"),fragments = paste0(pre,"_frag.gz"),
         counts = paste0(pre,"_int.gz"), log = file.path(folder,"FitHiC.fithic.log"),
         pass1 = file.path(folder,"FitHiC.fithic_pass1.res100000.txt"),
         calls = file.path(folder,"FitHiC.spline_pass1.res100000.significances.txt.gz"))
}
read_record <- function(path) {
    text <- readLines(path)
    value <- function(label) {
        found <- grep(label,text,value = TRUE)
        stopifnot(length(found)==1L)
        as.numeric(sub(label,"\\1",found))
    }
    data.table(
       intra_pairs = value("^Observed, Intra-chr in range: pairs= ([0-9]+).*"),
       intra_sum = value("^Observed, Intra-chr in range:.*totalCount= ([0-9]+).*"),
       inter_pairs = value("^Observed, Inter-chr all: pairs= ([0-9]+).*"),
       inter_sum = value("^Observed, Inter-chr all:.*totalCount= ([0-9]+).*"),
       possible = value("^Possible, Intra-chr in range: pairs= ([0-9]+).*"),
       unordered = value("^Possible, Intra-chr all: pairs= ([0-9.]+).*"),
       interChrProb = value("^Interchromosomal probability is (.*)"),
       bias_q05 = value("^5th quantile of biases: (.*)"),
       bias_q50 = value("^50th quantile of biases: (.*)"),
       bias_q95 = value("^95th quantile of biases: (.*)"),
       loci_total = value("^Out of ([0-9]+) loci.*"),
       loci_discarded = value("^Out of [0-9]+ loci ([0-9]+).*"))
}
