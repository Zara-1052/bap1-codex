# 66_noncg/section_66t0_symbol_versions.R
# Which Entrez-to-symbol release reproduces the archived DiffBind names?
# Unit  one versioned mapping by mouse Entrez ID
# Inputs  org.Mm.eg.db 3.20, 3.21, 3.22. See README for software retrieval.
# Outputs  66_noncg/tables/legacy86/{Entrez_symbols.tsv.gz,annotation_versions.tsv}
# Working directory  research/R. Rscript 66_noncg/section_66t0_symbol_versions.R
# The saved symbol table supports 66t3 without a separate package download.

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables/legacy86"
dir.create(out,showWarnings = FALSE)
databases <- c(v320 = system.file("extdata/org.Mm.eg.sqlite",package = "org.Mm.eg.db"),
     v321 = Sys.getenv("NONCG_SYMBOL_DB","software/org.Mm.eg.db/inst/extdata/org.Mm.eg.sqlite"),
     v322 = "/home/ubuntu/miniconda3/envs/cleave/lib/R/library/org.Mm.eg.db/extdata/org.Mm.eg.sqlite")
stopifnot(all(file.exists(databases)))
digests <- vapply(databases,function(path) digest::digest(file = path,algo = "sha256"),"")
stopifnot(digests["v321"] == "81fa95c9b95f80eb3a8ea84eafd9dfc23176c456fa2bb057d8f20eb00c5c35d8")
versions <- data.table(release = names(databases),package = "org.Mm.eg.db",
              version = c("3.20.0","3.21.0","3.22.0"),sha256 = unname(digests))

# 66t0.1  Never join one symbol version to another by text alone
# Entrez IDs are the key. Keep missing rows for retired and added IDs.
lookup <- function(file,column) {
    db <- DBI::dbConnect(RSQLite::SQLite(),file,flags = RSQLite::SQLITE_RO)
    on.exit(DBI::dbDisconnect(db))
    genes <- as.data.table(DBI::dbGetQuery(db,"SELECT gene_id, symbol FROM genes INNER JOIN gene_info USING (_id)"))
    stopifnot(!anyDuplicated(genes$gene_id))
    setnames(genes,"symbol",column)
    genes
}
data <- Map(lookup,databases,names(databases))
symbols <- Reduce(function(a,b) merge(a,b,by = "gene_id",all = TRUE),data)
versions[, n := vapply(data,nrow,1L)]
print(versions)
print(symbols[!is.na(v320) & !is.na(v321) & v320 != v321][1:6])
write_precise(symbols,file.path(out,"Entrez_symbols.tsv.gz"))
write_precise(versions,file.path(out,"annotation_versions.tsv"))
cat("Saved",nrow(symbols),"Entrez records and three source digests in",out,"\n")
