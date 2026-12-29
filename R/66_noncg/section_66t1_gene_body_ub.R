# 66_noncg/section_66t1_gene_body_ub.R
# Which H2AK119ub signal entered the earlier gene-level GST panels?
# Unit  one knownGene body and the first available transcript promoter
# Inputs  original February loop-class merged BigWigs and mm10 annotation
# Outputs  66_noncg/tables/legacy86/{gene_ub.tsv.gz,gene_signal.rds,
#          ub_scaling.tsv,ub_profiles.tsv}
# Working directory  research/R. Rscript 66_noncg/section_66t1_gene_body_ub.R

suppressPackageStartupMessages({
    library(data.table)
    library(GenomicRanges)
    library(GenomicFeatures)
    library(TxDb.Mmusculus.UCSC.mm10.knownGene)
    library(org.Mm.eg.db)
    library(rtracklayer)
})
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables/legacy86"
dir.create(out,showWarnings = FALSE)
folder <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),"loop-class")
paths <- file.path(folder,paste0("H2AK119ub_",c("ctrl","mut"),"_merged.bw"))
txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
canonical <- paste0("chr",c(1:19,"X","Y"))

# 66t1.1  Measure only standard-chromosome gene bodies of at least 500 bp
# The promoter takes the first available transcript in TxDb order. The
# historical symbol map is applied after the normalization population.
body <- keepSeqlevels(genes(txdb),canonical,pruning.mode = "coarse")
body <- body[width(body) >= 500L]
starts <- keepSeqlevels(promoters(txdb,upstream = 2000L,downstream = 2000L),canonical,pruning.mode = "coarse")
assignment <- AnnotationDbi::select(txdb,keys = names(starts),keytype = "TXNAME",columns = "GENEID")
id <- assignment$GENEID[match(names(starts),assignment$TXNAME)]
selected <- which(!is.na(id) & !duplicated(id))
promoter <- starts[selected]
names(promoter) <- id[selected]
shared <- intersect(names(body),names(promoter))
body <- body[shared]
promoter <- promoter[shared]
symbols <- AnnotationDbi::mapIds(org.Mm.eg.db,keys = shared,column = "SYMBOL",keytype = "ENTREZID",multiVals = "first")
stopifnot(identical(names(body),names(promoter)),all(width(promoter) == 4000L))
cat(length(body),"matched genes,",sum(!is.na(symbols)),"named genes\n")

# 66t1.2  The archived extraction averages signal over the whole interval
# including uncovered bases. Keep all raw means to distinguish a zero from
# a gene that eventually has no reportable change.
region_means <- function(path,regions) {
    measured <- rtracklayer::import.bw(path,which = regions)
    signal <- GenomicRanges::coverage(measured,weight = "score")
    chr <- as.character(seqnames(regions))
    values <- numeric(length(regions))
    for (ch in intersect(names(signal),unique(chr))) {
        i <- which(chr == ch)
        values[i] <- viewMeans(Views(signal[[ch]],ranges(regions[i])))
    }
    stopifnot(all(is.finite(values)))
    values
}
body_ctrl <- region_means(paths[1],body)
body_mut <- region_means(paths[2],body)
promoter_ctrl <- region_means(paths[1],promoter)
promoter_mut <- region_means(paths[2],promoter)
profiles <- data.table(path = paths,bytes = file.size(paths),
       sha256 = vapply(paths,function(path) digest::digest(file = path,algo = "sha256"),""))
write_precise(profiles,file.path(out,"ub_profiles.tsv"))

# 66t1.3  Fix the positive gene-body median separately in each genotype
# Apply the resulting control/mutant factor to all mutant measurements.
# A single lower-tail offset then defines both ratios and signal classes.
control <- median(body_ctrl[body_ctrl > 0])
mutant <- median(body_mut[body_mut > 0])
factor <- control / mutant
positive <- c(body_ctrl[body_ctrl > 0],body_mut[body_mut > 0] * factor)
offset <- max(.01,quantile(positive,.05))
scale <- data.table(control,mutant,factor,offset)
print(scale)
write_precise(scale,file.path(out,"ub_scaling.tsv"))
fold_change <- function(a,b) {
    mut <- b * factor
    above <- as.integer(a > offset) + as.integer(mut > offset)
    data.table(ctrl_signal = a,mut_signal = mut,log2fc = fifelse(above > 0L,log2((mut + offset)/(a + offset)),NA_real_),
        signal_class = c("no_signal","one_condition","quantifiable")[above + 1L])
}
gb <- fold_change(body_ctrl,body_mut)
pr <- fold_change(promoter_ctrl,promoter_mut)
print(gb[, .N,by = signal_class])
print(pr[, .N,by = signal_class])
setnames(gb,paste0("gb_",names(gb)))
setnames(pr,paste0("pr_",names(pr)))
values <- cbind(data.table(entrez_id = shared,symbol = unname(symbols[shared]),chr = as.character(seqnames(body)),
                       start = start(body),end = end(body),width = width(body)),gb,pr)
saveRDS(list(data = values,promoter = promoter,raw_mutant = cbind(body_mut,promoter_mut)),
         file.path(out,"gene_signal.rds"))
# Six decimal places were transferred from the original normalization.
# Remove only genes without a symbol and retain both signal classes.
export <- values[!is.na(symbol)]
fields <- grep("_(signal|log2fc)$",names(export),value = TRUE)
export[, (fields) := lapply(.SD,round,digits = 6L),.SDcols = fields]
print(export[symbol == "Grip2"])
write_precise(export,file.path(out,"gene_ub.tsv.gz"),digits = 15L)
cat("Saved",nrow(export),"genes and the unrounded signals in",out,"\n")
