# Rscript verification/chromatin/check_29pr15.R from research/R
# Inspect the terminal evidence of four early Polycomb failures whose
# original source bytes are absent. Only the expressions in the logs
# and their observable inputs are checked. No historical source is run.
source("verification/chromatin/compare_tables.R")
source("shared/precision.R")
base <- "../investigations/polycomb/logs"
scope <- fread("29_protocol/tables/expanded/still_missing.tsv")
dest <- "verification/chromatin/history/check_stops"
dir.create(dest,showWarnings=FALSE)
read_failure <- function(log) {
  text <- readLines(file.path(base,log))
  record <- scope[first_example==log]
  stopifnot(nrow(record)==1L,record$state=="failed",startsWith(tail(text,1L),"exit 1 "),
            any(startsWith(text,record$sha)))
  text
}

# 1. The absent row field in the anchor log left no old table. Show
# that the explicit row keys in the revised solution precede filtering.
text <- read_failure("anchors.log")
stopifnot(any(grepl("has no attribute 'row'",text,fixed=TRUE)))
records <- rbindlist(lapply(c("ub","ac","atac"),function(label) {
  source <- fread(file.path("03_regions/tables",paste0(label,".tsv.gz")))
  source[,zero_based:=.I-1L]
  chosen <- source[valid_summit==TRUE]
  saved <- readRDS(file.path("29_polycomb/tables/landmarks",paste0(label,"_anchor.rds")))
  stopifnot(nrow(chosen)==nrow(saved),all(chosen$zero_based==saved$row),
            all(saved$landmark==paste0(label,"_",saved$row)),
            all(chosen$start==saved$start),all(chosen$end==saved$end))
  data.table(assay=label,rows=nrow(source),included=nrow(chosen),excluded=nrow(source)-nrow(chosen),
             different_if_renumbered=sum(chosen$zero_based!=seq_len(nrow(chosen))-1L))
}))
print(records)
fwrite(records,file.path(dest,"anchor_identity.tsv"),sep="\t")

# 2. R's identical() includes attributes. Recover the actual failure
# on the original object, then remove only the names attribute.
text <- read_failure("k36me3_source.log")
stopifnot(any(grepl("identical(labs, colnames(x)[4:15])",text,fixed=TRUE)))
rds <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),
                 "mariner_hi-c/peaks/H3K36me3/all/diffbind_H3K36me32_all_object.rds")
d <- readRDS(rds)
labs <- as.character(d$samples$SampleID)
alignment <- colnames(d$binding)[4:15]
stopifnot(!identical(labs,alignment),identical(labs,unname(alignment)),identical(labs,names(alignment)))
names <- data.table(column=4:15,sample=labs,binding=unname(alignment),attribute=names(alignment))
fwrite(names,file.path(dest,"dba_labels.tsv"),sep="\t")
cat(nrow(d$binding),"peak rows. All twelve sample labels identical after removing names.\n")

# 3. Check the completed statements preceding the fixed-width stop.
# Keep the recovery deviations at their own earlier 1e-8 (rank matrix)
# and 1e-5 (logit) bounds. These are implementation comparisons, not
# adjustments to the statistics in the early model.
text <- read_failure("legacy.log")
d <- "29_k36/tables/legacy"
first <- grep("^ +mc_diff +hmc_diff",text)
block <- strsplit(trimws(text[first:(first+9L)])," +")
expected <- as.data.table(do.call(rbind,block[-1]))
setnames(expected,c("index",block[[1]]))
expected[,(block[[1]]):=lapply(.SD,as.integer),.SDcols=block[[1]]]
compare_tables("legacy_denominators",fread(file.path(d,"old_corr_n.tsv")),expected,"index",directory=dest)
training <- fread(file.path(d,"classification_population.tsv.gz"))
complete <- strsplit(grep("^complete ",text,value=TRUE)," +")[[1]]
stopifnot(sum(training$observed)==as.integer(complete[2]),
          sum(training$observed & training$hyper)==as.integer(complete[4]))
labels <- fread(file.path(d,"classification_labels.tsv.gz"))
frequency <- labels[,.N,by=order_me3first]
i <- which(text=="order_me3first")
counts <- do.call(rbind,strsplit(text[(i+1L):(i+6L)]," +"))
compare_tables("legacy_frequencies",frequency,data.table(order_me3first=counts[,1],N=as.integer(counts[,2])),
               "order_me3first",directory=dest)
i <- grep("^hyper [0-9]",text)
part <- text[i:(i+5L)]
stopifnot(nrow(labels)==as.numeric(strsplit(part[1]," +")[[1]][2]))
part[1] <- sub("^hyper [0-9]+ ","",part[1])
totals <- do.call(rbind,strsplit(part," +"))
actual <- vapply(totals[,1L],function(k)sum(labels[[k]]),0)
stopifnot(all(actual==as.integer(totals[,2L])))
source <- fread(file.path(d,"old_paths.tsv"))
lab <- fread(source[key=="logistic",path])
current <- fread(file.path(d,"old_recovered_model.tsv"))
estimate_gap <- max(abs(current$estimate-lab$estimate[match(current$term,lab$term)]))
a <- fread(file.path(d,"correlations.tsv"))
b <- fread(source[key=="correlations",path])
stopifnot(identical(names(b)[-1L],b$variable),identical(names(a)[-1L],a$index))
matrix_gap <- max(abs(as.matrix(a[,-1L])-as.matrix(b[,-1L])))
old_matrix <- as.numeric(sub("recover matrix max error ","",grep("^recover matrix",text,value=TRUE)))
differences <- data.table(statistic=c("correlation","logit"),reported=c(old_matrix,as.numeric(tail(complete,1L))),
                          R=c(matrix_gap,estimate_gap),method_bound=c(1e-8,1e-5))
stopifnot(all(differences$reported<differences$method_bound),all(differences$R<differences$method_bound))
write_precise(differences,file.path(dest,"residuals.tsv"))
print(differences)
peaks <- fread(source[key=="me2",path],select=c("seqnames","start","end","width"))
peaks[,row:=.I]
stopifnot(any(grepl("assert p.width.eq(401).all()",text,fixed=TRUE)),sum(peaks$width!=401)==438L)
fwrite(peaks[width!=401],file.path(dest,"wide_intervals.tsv"),sep="\t")
print(peaks[width!=401][1])

# 4. How far did the matching loop get? Do not infer the exact old
# term list. Identify the corresponding unsupported later fit.
text <- read_failure("gene_link_train.log")
keys <- grep("^active [0-9]+ genic",text)
original <- as.integer(regmatches(text[keys],gregexpr("[0-9]+",text[keys]))[[1]])
matched <- readRDS("29_polycomb/tables/prediction/matched_sites.rds")
sites <- fread("29_gene_links/tables/genelink_training_sites.tsv.gz")
sizes <- c(sum(!matched$held),nrow(sites),uniqueN(sites$ensembl),sum(sites$strict_inside))
stopifnot(identical(original,sizes))
reached <- do.call(rbind,strsplit(text[keys+1:3]," +"))
representatives <- fread("29_gene_links/tables/genelink_training_representatives.tsv.gz")
support <- fread("29_gene_links/tables/genelink_training_support.tsv.gz")
observed <- representatives[,.N,by=definition][match(reached[,1],definition)]
stopifnot(all(observed$N==as.integer(reached[,2])))
one <- support[definition %in% reached[,1] & success==FALSE]
stopifnot(nrow(one)==1L,one$definition=="inside",any(grepl("weighted_smd.abs().max()<1e-5",text,fixed=TRUE)))
print(one[,.(definition,score,mode,n,reason)])
fwrite(one,file.path(dest,"later_unsupported.tsv"),sep="\t",na="NA")
fwrite(observed,file.path(dest,"representatives.tsv"),sep="\t")
cat("Checked four historical stopping records. No claim to missing program bytes.\n")
