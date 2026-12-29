# Rscript verification/contacts/check_66a0.R
# Independent checks of all surviving per-library laboratory logs.
# A missing raw input stays unavailable, irrespective of any aggregate match.
source("verification/contacts/compare.R")
folder <- "66_noncg/tables"
deep <- "/data2/codex/repos/emseq-repo/logs"
inputs <- fread(file.path(folder,"raw_CH_sources.tsv"))
current <- fread(file.path(folder,"deep_source_summary.tsv"))
stopifnot(nrow(inputs) == 32L,nrow(current) == 16L,!anyNA(inputs$source))
roots <- c("/data2/codex/repos","/data2/codex/work","/data/fastq","/data/rs_256","/data2/rs_256","/media/rs_256")
files <- system2("find",args = c(roots,"-type","f","\\(","-iname","'*.methylkit.gz'","-o","-iname",
                          "'CH[GH]_context_*.txt.gz'","\\)"),stdout = TRUE)
stopifnot(is.null(attr(files,"status")))
availability <- inputs[,.(sample,method,source,found = source %in% basename(files))]
write_precise(availability,"verification/contacts/66a0_availability.tsv")
print(availability[,.N,by = .(method,found)])
history <- list()
for (context in c("CH","CA")) {
    type <- if (context == "CA") "mca_aggregate" else "mch_aggregate"
    for (log in Sys.glob(file.path(deep,type,"*.out"))) {
        lines <- gsub(",","",readLines(log),fixed = TRUE)
        value <- function(key) {
            select <- grep(key,lines,fixed = TRUE,value = TRUE)
            stopifnot(length(select) >= 1L)
            a <- strsplit(select[1],key,fixed = TRUE)[[1]]
            strsplit(trimws(tail(a,1)),"[[:space:]]+")[[1]][1]
        }
        num <- function(key) as.numeric(value(key))
        id <- value("Sample:")
        history[[paste(context,id)]] <- data.table(sample = id,context,total_from_filter = num("Total sites:"),
             n_gene = num("Gene bodies loaded:"),n_observed = num("Genes with CH sites:"),
             overlaps = num("Overlapping pairs:"),median_sites = num("Median CH sites/gene:"),
             median_coverage = num("Median total coverage/gene:"),body_rate = num("Gene-body mCH rate:"),
             lambda_sites = num("Lambda sites:"),lambda_coverage = num("total coverage:"),
             lambda_rate = num("Lambda CH rate:"))
    }
}
d <- copy(current)
d[, `:=`(body_rate = round(body_rate,4),lambda_rate = round(lambda_rate,4))]
write_comparisons(list(check_columns(d,rbindlist(history),"aggregate and filter logs",c("sample","context"))),"66a0.tsv")
