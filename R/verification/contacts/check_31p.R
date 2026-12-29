# Historical directed permutation matrix checks, including the analyses
# whose original plot or matrix was retained but not the raw placements.
source("verification/contacts/compare.R")
source("31_panels/historical/crosswise_inputs.R")
versions <- fread(file.path(out,"versions.tsv"))
recorded <- fread(file.path(out,"recorded.tsv"))
matrix_set <- readRDS(file.path(out,"matrices.rds"))
summary <- fread(file.path(out,"statistics.tsv"))
results <- fread(file.path(out,"combined.tsv"))
direct <- fread(file.path(out,"direct_counts.tsv"))
saturation <- fread(file.path(out,"saturation.tsv"))
tests <- list()
path_info <- list()
ids <- c("archive","source","target")
tests$raw <- check_columns(direct,recorded[startsWith(archive,"July")],"recovered July pairs",ids,
                           fields=c("n_query","n_target","overlaps"))
tests$restored <- check_columns(summary[,.(archive,source,target,overlaps,standardized,normalized,padj=Pvalue)],
                    recorded,"restored normalized scores",ids,
                    fields=c("overlaps","standardized","normalized","padj"),exact=c("overlaps","standardized","padj"),
                    tolerance=1e-13)
compiled <- function(file) {
    x <- read.csv(file,check.names=FALSE,stringsAsFactors=FALSE)
    setDT(x)
}
matrix_test <- function(actual,path,label,rows=TRUE) {
    reference <- if (rows) as.matrix(read.csv(path,check.names=FALSE,row.names=1L)) else
                           as.matrix(read.csv(path,check.names=FALSE))
    stopifnot(identical(colnames(reference),colnames(actual)))
    if (rows) stopifnot(identical(rownames(reference),rownames(actual)))
    check_columns(list(value=as.vector(actual)),list(value=as.vector(reference)),label,
                  tolerance=1e-12,relative=1e-13)
}
catalog <- list()
for (run in versions$archive) {
    folder <- dirname(versions[archive==run,path])
    locate <- function(pattern) {
        f <- list.files(folder,pattern=pattern,full.names=TRUE)
        if (length(f)!=1L) stop("Expected one file ",pattern," in ",folder)
        f
    }
    x <- matrix_set[[run]]
    tests[[paste(run,"matrix")]] <- matrix_test(x$values,locate("_matrix[.]csv$"),paste(run,"association"))
    for (label in c("X","Y")) {
       tests[[paste(run,label)]] <- matrix_test(x[[paste0("cor",label)]],
            locate(paste0("_correlation_",label,"[.]csv$")),paste(run,label),FALSE)
    }
    details <- compiled(locate("_multi[.]csv$"))
    keys <- sub("[.]order[.]id$","",grep("[.]order[.]id$",names(details),value=TRUE))
    measured <- rbindlist(lapply(keys,function(k) {
        field <- function(s) details[[paste0(k,".",s)]]
        data.table(source=k,target=field("name"),n_query=field("n_regionA"),n_target=field("n_regionB"),
              overlaps=field("n_overlaps"),p=field("p_value"),Pvalue=field("adj.p_value"),
              standardized=field("z_score"),normalized=field("norm_zscore"))
    }))
    values <- copy(summary[archive==run])
    values[,source:=make.names(source)]
    tests[[paste(run,"multi")]] <- check_columns(values,measured,paste(run,"multi"),c("source","target"),
         tolerance=1e-12,exact=c("n_query","n_target","overlaps","standardized","Pvalue"))
    if (run!="March") {
        combined <- compiled(locate("_combined_results[.]csv$"))
        selected <- results[archive==run]
        for (type in c("complete","significant")) {
            actual <- if (type=="complete") selected else selected[Padj<.05]
            prior <- if (type=="complete") combined else compiled(locate("_significant_results[.]csv$"))
            tests[[paste(run,type)]] <- check_columns(actual,prior,paste(run,type),c("QuerySet","TargetSet"),
                  fields=names(prior),tolerance=1e-12,relative=1e-13,exact=c("overlap_bp","expected_bp","Pvalue"))
        }
    }
    if (run%in%c("March","June","July6")) {
        tests[[paste(run,"saturation")]] <- check_columns(saturation[archive==run],
                  compiled(locate("_saturation[.]csv$")),paste(run,"saturation"),"set",tolerance=1e-13,exact="size")
    }
    if (run=="July7") {
        tests$partitions <- check_columns(fread(file.path(out,"partitions.tsv")),
              compiled(locate("_contingency[.]csv$")),"partition counts",c("comparison","compartment","target"),
              tolerance=1e-12)
        tests$odds <- check_columns(fread(file.path(out,"compartment_odds.tsv")),
              compiled(locate("_AB_oddsratio[.]csv$")),"feature odds","feature",tolerance=1e-12,exact=c("A_hits","B_hits"))
    }
    files <- list.files(folder,full.names=TRUE,pattern="[.](csv|pdf|rds|RData)$")
    catalog[[run]] <- data.table(file=files,bytes=unname(file.size(files)),sha256=vapply(files,
                      function(f) digest::digest(file=f,algo="sha256"),""))
}
index <- rbindlist(catalog,idcol="archive")
write_precise(index,"verification/contacts/31p_source_versions.tsv")
copy <- "../reviews/histone_overlap/earlier/resampled_candidates.pdf"
stopifnot(index[archive=="June" & endsWith(file,"_associations.pdf"),sha256]==
                 digest::digest(file=copy,algo="sha256"))
display <- fread(file.path(out,"display.tsv.gz"))
for (i in unique(display$archive)) {
    z <- display[archive==i & metric=="association"]
    M <- matrix_set[[i]]$values
    stopifnot(all(z$value==M[cbind(match(z$X,rownames(M)),match(z$Y,colnames(M)))]))
}
tests$June <- check_columns(summary[archive=="June",.(source,target,log2_ratio)],
              fread(file.path(rna,"earlier_stats.tsv"))[archive=="June",.(source,target,log2_ratio=log2_oe)],
              "independent June orientation",c("source","target"),tolerance=1e-12)
write_comparisons(tests,"31p.tsv")
