# Rscript verification/contacts/check_38t.R
# Verify the direct reassessment in synthesis/code/verify.py. Membership,
# discrete thresholds, training samples and signs must agree exactly.
# Use 1e-10 for covariance and pool means, with 5.01e-12 relative on
# 12 significant digit plot exports. Direct ridge terms and forecasts
# must agree to 1e-9. Comparing against 38p2 also uses its prespecified
# 1e-8 allowance for the subtraction of training moments.
source("verification/contacts/compare.R")
source("shared/formats.R")
root <- "38_gene_contacts/tables"
folder <- file.path(root, "synthesis")
source_table <- "../synthesis/data"
probes <- "verification/contacts/38_synthesis"
new <- function(name) fread(file.path(folder,paste0(name,".tsv")))
archive <- function(name) as.data.table(read_parquet(file.path(probes,paste0(name,".parquet"))))
checks <- list()
check_pair <- c("feature","side")
x <- new("covariance")
y <- fread(file.path(probes,"covariance.tsv"))
checks$omits <- check_columns(x,y,"four covariance decompositions","mark",tolerance=1e-10)
checks$between_methods <- check_columns(x,new("between_genes"),"two covariance methods","mark",
    fields=c("bins","genes","mean","lo","hi"),exact=c("bins","genes"),tolerance=1e-10)
checks$bins <- check_columns(fread(file.path(folder,"tail_means.tsv.gz")),archive("extremes"),
    "equality of both tail means by gene",c("gene","mark","side"),tolerance=1e-10)
positions <- fread(file.path(folder,"tail_positions.tsv.gz"))
weights <- readRDS(file.path(root,"scale_weights.rds"))[reference=="ac20"]
positions[, sign:=fcase(side=="high",1L,side=="low",-1L,default=0L)]
weights[, sign:=sign(within)]
checks$positions <- check_columns(positions,weights,"two tail selections",fields=c("chrom","start","gene","sign"))
effects <- new("tail_effects")
checks$effects <- check_columns(effects,new("activity_extremes"),"simple tails vs all pairs",
    check_pair,fields=names(effects),tolerance=1e-10,exact="genes")
gene_means <- fread(file.path(folder,"tail_means.tsv.gz"))
gap <- dcast(gene_means[mark=="T"],gene ~ side, value.var="effect")
stopifnot(sum(gap$high>gap$low)==2109L,sum(gap$high-gap$low>1)==1427L,sum(gap$high-gap$low< -1)==335L)
checks$plota <- check_columns(new("between_genes"),fread(file.path(source_table,"between_genes.tsv")),
    "gene scale panel A","mark",exact=c("bins","genes"),tolerance=1e-10,relative=5.01e-12)
checks$plotb <- check_columns(new("activity_extremes"),fread(file.path(source_table,"activity_extremes.tsv")),
    "gene scale panel B",check_pair,exact=c("genes","screen","positive","negative","above1","below1"),
    tolerance=1e-10,relative=5.01e-12)
points <- new("activity_pools")
checks$points <- check_columns(points,melt(effects,id.vars=check_pair,measure.vars=c("F1","F2","M1","M2"),
    variable.name="pool",value.name="change"),"four contrasts per tail",c(check_pair,"pool"),tolerance=1e-10)
stopifnot(all(points$x>.46 & points$x<4.54),all(points$change> -2.95 & points$change<2.97))

# Genomic order is preserved within genes, while the gene-mean matrix
# is sorted by numeric ID in this independent implementation.
training <- new("transfer_training")
checks$training <- check_columns(training,fread(file.path(probes,"training.tsv")),
    "standardization and coefficients",c("level","test","chrom","term"),tolerance=1e-9)
for (mode in c("within","between")) {
    d <- readRDS(file.path(folder,paste0("transfer_",mode,".rds")))
    prior <- archive(mode)
    checks[[mode]] <- check_columns(d,prior,paste(mode,"direct forecasts"),tolerance=1e-9,exact=c("gene","start"))
    old <- readRDS(file.path(root,"batch_transfer",paste0("all_",mode,"_gene.rds")))
    idx <- if (mode=="within") seq_len(nrow(d)) else match(d$gene,old$unit)
    stopifnot(!anyNA(idx),!anyDuplicated(idx),nrow(d)==length(old$unit),
              identical(old$trained_on[1:4],c("T2","T1","F2","F1")))
    terms <- training[level==mode]
    for (k in 1:19) {
        use <- old$chromosome != k
        stopifnot(all(terms[chrom==k,n_training]==sum(use)),
                  all(abs(terms[chrom==k,alpha]-.02*sum(old$mass[use]))<1e-10))
    }
    # Reconcile every prediction to the earlier covariance subtraction.
    output <- c("T1","T2","F1","F2")
    methods <- unique(terms$test)
    first <- list()
    for (model in methods) for (j in seq_along(output)) {
        first[[paste(model,output[j],sep="_")]] <- old$predictions[[model]][idx,j]
    }
    checks[[paste(mode,"moments")]] <- check_columns(d,as.data.table(first),
        paste(mode,"direct vs subtracted moments"),tolerance=1e-8)
}
scores <- rbind(new("transfer_scores"),new("transfer_changes"),fill=TRUE)
selected <- function(x) x[weight=="gene" & scope=="all" & test %in% scores$test & outcome %in% scores$outcome]
for (version in c("connected","original")) {
    parent <- if (version=="connected") root else "../investigations/gene_contacts/results"
    ref <- selected(fread(file.path(parent,"scale_q2.tsv")))
    for (z in list(ref,scores)) z[, positive:=score>0]
    checks[[version]] <- check_columns(scores,ref,paste(version,"Q2 and increments"),
        c("level","test","outcome"),fields=c("score","positive"),tolerance=1e-8)
}
# Recover all displayed integer fractions and eight signed labels.
extract <- function(path,pattern) {
    lines <- system2("pdftotext",c("-layout",path,"-"),stdout=TRUE)
    lines <- gsub("−","-",lines,fixed=TRUE)
    sort(unlist(regmatches(lines,gregexpr(pattern,lines))))
}
old <- "../synthesis/figures/gene_scale.pdf"
fresh <- "38_gene_contacts/figures/gene_scale.pdf"
for (path in c(old,fresh)) {
    numbers <- extract(path,"[+-][0-9]+[.][0-9]{2}")
    stopifnot(identical(numbers,sort(sprintf("%+.2f",effects$estimate))))
    percentages <- extract(path,"[0-9]+%")
    intended <- sprintf("%.0f%%",c(100*x$mean,100-100*x$mean))
    stopifnot(all(table(factor(percentages,levels=unique(intended)))>=table(intended)[unique(intended)]))
}
write_comparisons(checks,"38t.tsv")
