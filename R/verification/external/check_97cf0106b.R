# Rscript verification/external/check_97cf0106b.R
# Keep the original q tolerance. Trace each difference to direct BED
# text and test an alternative decimal operation for these inputs only.
source("shared/precision.R")
suppressPackageStartupMessages(library(dplyr))
exceptions <- read.delim("verification/external/97cf_q_exceptions.tsv")
raw <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c",
     "biomodal/downstream/modality/outputs/run-5/outputs_CG/Results",
     "gencode.vM25.mouse.genes.annotation/DMR_20260402_191818")
read_q <- function(mark) {
    f <- file.path(raw,paste0("DMR_",mark,"_control__mutant_20260402_191818.bed"))
    x <- read.delim(f,colClasses="character",check.names=FALSE,quote="")
    x %>% transmute(mark,gene=Name,chrom=Chromosome,start=Start,end=End,
         raw=dmr_qvalue,decimal=as.numeric(raw)) %>% group_by(gene) %>%
         slice_min(decimal,n=1,with_ties=FALSE) %>% ungroup()
}
calls <- bind_rows(read_q("mc"),read_q("hmc"))
# Writing the decimal as an integer times a power of ten may require
# a subnormal intermediate. That is a diagnostic and not a replacement
# for reading the actual string. Evaluate all extreme values and keep a
# negative control where the operation does not recover historical values.
literal <- function(x) {
    parts <- strsplit(x,"e",fixed=TRUE)[[1]]
    coefficient <- as.numeric(sub(".","",parts[1],fixed=TRUE))
    digits <- nchar(sub(".*[.]","",parts[1]))
    exponent <- as.numeric(parts[2])-digits
    coefficient*10^exponent
}
joint <- read.delim(file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),
    "mariner_hi-c/biomodal/downstream/plots/visualizations/tables/coordinated_changes.tsv"))
printed <- bind_rows(transmute(joint,gene,mark="mc",old=mc_q), transmute(joint,gene,mark="hmc",old=hmc_q))
extreme <- calls %>% inner_join(printed,by=c("gene","mark"),relationship="one-to-one") %>%
    filter(decimal>0,decimal<1e-289) %>% mutate(split_product=vapply(raw,literal,0),
           direct_diff=abs(decimal-old)>old*1e-13,
           alternative_diff=abs(split_product-old)>old*1e-13)
print(count(extreme,direct_diff,alternative_diff))
write_precise(extreme,"verification/external/97cf_extreme_q.tsv")
diagnosed <- exceptions %>% left_join(calls,by=c("gene","mark"),relationship="many-to-one") %>%
    mutate(split_product=vapply(raw,literal,0),match_BED=abs(candidate/decimal-1)<1e-13,
           match_split=abs(archived/split_product-1)<1e-13,
           raw_height=-log10(pmax(decimal,1e-300)),old_height=-log10(pmax(archived,1e-300)),
           shift=raw_height-old_height)
print(diagnosed[c("analysis","gene","raw","match_BED","match_split","shift")])
write_precise(diagnosed,"verification/external/97cf_q_diagnostic.tsv")
stopifnot(all(diagnosed$match_BED),all(diagnosed$match_split),!any(diagnosed$changed_call))
cat("Largest absolute plotted shift",max(abs(diagnosed$shift)),"\n")
