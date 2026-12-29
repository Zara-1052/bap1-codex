# 97_conference/peak_symbols.R
# Read a 97cf02 peak assignment by stable Entrez ID. Translation from
# the three historical symbol releases was done once in 66t0. The local
# ChIPseeker installation uses 3.20. The archived DiffBind summaries
# use names consistent with 3.21. Show the symbol changes explicitly.
lookup <- data.table::fread("66_noncg/tables/legacy86/Entrez_symbols.tsv.gz",
                  colClasses=c(gene_id="character"),data.table=FALSE)
peak_symbols <- function(stem) {
    file <- file.path("97_conference/tables/assignments",paste0(stem,".tsv.gz"))
    x <- data.table::fread(file,colClasses=c(entrez="character"),data.table=FALSE,na.strings="NA")
    i <- match(x$entrez,lookup$gene_id)
    x$v320 <- lookup$v320[i]
    x$v321 <- lookup$v321[i]
    x$v322 <- lookup$v322[i]
    disagreement <- which(!is.na(x$gene) & x$gene!=x$v320)
    if (length(disagreement)) {print(x[head(disagreement),]); stop("Entrez ID or symbol disagreement")}
    x
}
