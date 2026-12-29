# 91_alignment/section_91i_fixed_models.R
# At fixed peaks, how many genotype differences survive a change of count unit?
# Unit  a consensus interval across one mark's libraries
# Inputs  per-setting matrices and depths from 91f and raw S48 recount from 91g
# Outputs  91_alignment/tables/fits/ with coefficients, calls, designs and scales
# Working directory  research/R. Rscript 91_alignment/section_91i_fixed_models.R
# Use diffbind R with DESeq2 1.46.0. Independent filtering is left on.

suppressPackageStartupMessages({library(DESeq2);library(BiocParallel);library(data.table)})
setDTthreads(1L)
register(SerialParam())
source("shared/precision.R")
# BAP1_PEAK_START=workbook selects the corrected labels from 92o3.
# Raw laboratory counts and sample definitions stay on their original paths.
source("92_provenance/overlay_paths.R")
original_panel <- "91_alignment/tables"
input <- if (workbook_start) file.path(overlay_root,"alignment") else original_panel
dir <- file.path(input,"fits")
dir.create(dir,showWarnings=FALSE)
models <- fread(file.path(original_panel,"model_columns.tsv"),colClasses="character")
main <- c("mecp2_adult","ring1b_3rep","p12ub_250823","adultub_fullpeak")
settings <- c("Q0","Q10","Q15","Q30","Q0D","Q15D","Q30D")
alpha <- .05
cat("DESeq2",as.character(packageVersion("DESeq2")),"\n")

# 91i.1  Specify a single P12 fit ----------------------------------------
# The audit mimicked the original genotype-only model. The collection
# pair is retained for inspection but is absent from this design.
design_for <- function(run_id) {
    libraries <- models[run==run_id]
    data.frame(row.names=libraries$column,pair=libraries$pair,
               Condition=factor(libraries$condition,levels=c("ctrl","mut")))
}
design <- design_for("p12ub_250823")
print(design)
print(model.matrix(~Condition,design))

# 91i.2  Separate doubled counts and the raw unfiltered BAM ----------------
# Multiplying observations by two approximately recovers read counts if
# both mates hit the same site. This changes the mean-variance relation
# even though normalization factors stay fixed. S48 also contributes
# non-proper alignments in the laboratory overlap route.
prepare <- function(registry,setting) {
    double <- endsWith(setting,"x2")
    lab <- startsWith(setting,"Q15LAB")
    base <- if (lab) "Q15" else sub("x2$","",setting)
    m <- registry$counts[[base]]
    sizes <- registry$depths
    sizes <- sizes[sizes$setting==base]
    lib <- sizes$libsize_reads_div2[match(colnames(m),sizes$column)]
    names(lib) <- colnames(m)
    if (double) {
        m <- 2*m
        lib <- 2*lib
    }
    if (lab) {
        observed <- read.delim(file.path(original_panel,"overlap/S48mut1_pairs_15_counts.tsv.gz"))
        depth <- fread(file.path(original_panel,"overlap/S48mut1_pairs_15_summary.tsv"))
        stopifnot(identical(observed$site,as.integer(rownames(m))))
        change <- data.table(site=observed$site,pair_counts=m[,"S48mut1"],direct=observed$n)
        cat(sum(change$pair_counts!=change$direct),"S48 site changes\n")
        write_precise(change,file.path(dir,"S48_replacement.tsv.gz"))
        m[,"S48mut1"] <- observed$n
        # The first emulation used the zero-decimal printed depth. Preserve
        # the exact odd number of passing reads as a separate sensitivity.
        lib["S48mut1"] <- if (setting=="Q15LAB") depth$displayed_size else depth$size
    }
    storage.mode(m) <- "integer"
    list(matrix=m,sizes=lib)
}

# 91i.3  One model per count matrix ---------------------------------------
# Compute mutant minus control log2 fold changes. An unavailable raw or
# adjusted P value becomes 1 in the audit. Keep the flags distinguishing
# unavailable and finite values for every interval.
fit_model <- function(run_id,version,setting,registry) {
    sample_data <- design_for(run_id)
    x <- prepare(registry,setting)
    stopifnot(identical(rownames(sample_data),colnames(x$matrix)),all(x$sizes>0))
    dds <- DESeqDataSetFromMatrix(x$matrix,sample_data,~Condition)
    sizeFactors(dds) <- x$sizes/mean(x$sizes)
    dds <- estimateDispersions(dds,fitType="local",quiet=TRUE)
    dds <- nbinomWaldTest(dds,quiet=TRUE)
    fit <- results(dds,contrast=c("Condition","mut","ctrl"))
    sites <- data.table(site=as.integer(rownames(x$matrix)),baseMean=fit$baseMean,log2FC=fit$log2FoldChange,
              uncertainty=fit$lfcSE,pvalue=fit$pvalue,padj=fit$padj,dispersion=dispersions(dds))
    sites[,`:=`(missing_p=is.na(pvalue),missing_adjusted=is.na(padj))]
    sites[missing_p==TRUE,pvalue:=1]
    sites[missing_adjusted==TRUE,padj:=1]
    sites[,direction:=ifelse(padj<alpha,sign(log2FC),0)]
    info <- data.table(run=run_id,version=version,setting,column=names(x$sizes),
                       depth=as.numeric(x$sizes),factor=as.numeric(sizeFactors(dds)),sample_data)
    summary <- sites[,.(n_sites=.N,n_fdr05=sum(padj<alpha),n_up=sum(direction>0),n_down=sum(direction<0),
                     absent_p=sum(missing_p),absent_q=sum(missing_adjusted))]
    summary[,`:=`(version=version,setting=setting,
            size_factors=paste(round(as.numeric(sizeFactors(dds)),4),collapse=","))]
    list(estimates=sites,design=info,summary=summary)
}
plan <- rbind(
    data.table(run=rep(main,each=length(settings)),version=rep(main,each=length(settings)),setting=settings),
    data.table(run=rep(c("p12ub_250823","ring1b_3rep"),each=6L),
               version=rep(c("p12ub_250823x2","ring1b_3repx2"),each=6L),
               setting=paste0(setdiff(settings,"Q10"),"x2")),
    data.table(run="mecp2_adult",version="mecp2s48lab",setting=c("Q15LAB","Q15LAB_exact")))
# Only the adult public ubiquitin site geometry changes here.
if (workbook_start) plan <- plan[version=="adultub_fullpeak"]
focus <- Sys.getenv("AUDIT_FIT_GROUPS","")
if (nzchar(focus)) plan <- plan[version %in% strsplit(focus,",",fixed=TRUE)[[1]]]
stopifnot(nrow(plan)>0)
for (id in unique(plan$version)) {
    current <- plan[version==id]
    run_id <- unique(current$run)
    registry <- readRDS(file.path(input,"matrices",paste0(run_id,".rds")))
    for (s in current$setting) {
        cat(format(Sys.time()),run_id,s,"\n")
        result <- fit_model(run_id,id,s,registry)
        print(result$summary)
        saveRDS(result,file.path(dir,paste0(id,"_",s,".rds")))
        invisible(gc(FALSE))
    }
}
cat("Saved",nrow(plan),"genotype models in",dir,"\n")
