# 31_panels/section_31a2_homer_models.R
# How did six independent Hi-C libraries yield the PC1 and domain inclusion calls?
# Unit  a 25 kb PC1 bin or a called domain within a single age and release
# Inputs  31a1 adult tracks, six measurements in the paper's HOMER tables and
#         earlier mariner annotations before differential testing
# Outputs  31_panels/tables/homer/{paper,mariner,bed}_*.rds, models.tsv and design.tsv
# Working directory  research/R. Rscript 31_panels/section_31a2_homer_models.R

suppressPackageStartupMessages({library(data.table); library(limma)})
source("shared/precision.R")
setDTthreads(1L)
lab <- Sys.getenv("LAB_RS","/data2/rs_256")
repos <- Sys.getenv("REPOS","/data2/codex/repos")
paper <- file.path(lab,"hic/cool/paper/reference/homer")
earlier <- file.path(repos,"mariner_hi-c/tads/tad-pc-analysis/inputs")
out <- "31_panels/tables/homer"
adult_tracks <- readRDS(file.path(out,"adult_tracks.rds"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
samples <- c(paste0("ctrl_M",1:3),paste0("mut_M",1:3))
genotype <- factor(sub("_M[1-3]$","",samples),levels=c("ctrl","mut"))
design <- model.matrix(~genotype)
rownames(design) <- samples
print(design)
write_precise(data.table(sample=samples,genotype,design),file.path(out,"design.tsv"))

# 31a2.1  Locate the six assay measurements without selecting a result column
# For adult PC1 take only the gene labels, row order and coordinates
# from the annotation. The six values come from 31a1. The unreduced
# input family includes nonautosomal loci even though the overlap
# figures later display only autosomes. Keep one ID and its coordinates.
read_homer <- function(file,assay) {
    columns <- if (assay=="PC1") 20:25 else 11:16
    header <- names(fread(file,nrows=0L,header=TRUE))
    located <- header[columns]
    valid <- mapply(function(label,name) grepl(paste0("/",label,"/"),name,fixed=TRUE),
                    samples,located,USE.NAMES=FALSE)
    if (!all(valid)) { print(located[!valid]); stop("Unexpected library order") }
    extra <- if (assay=="PC1") 16L else 9L
    from_track <- assay=="PC1" && grepl("adult_compartments[.]txt$|late/diffPC/",file)
    if (from_track) {
        table <- fread(file,header=TRUE,select=c(1:4,extra))
        setnames(table,c("id","chrom","start","end","gene"))
        index <- adult_tracks$locations[table,on=.(id,chrom,start,end),which=TRUE]
        if (anyNA(index)) { print(table[which(is.na(index))[1]]); stop("Unmatched adult annotation") }
        stopifnot(length(index)==nrow(adult_tracks$locations),!anyDuplicated(index))
        measurements <- adult_tracks$fixed[index,,drop=FALSE]
        # A value formatted as -0.000 in mariner is plain 0 in the
        # paper export. Keep the signed zero only in the mariner copy.
        if (endsWith(file,"adult_compartments.txt")) measurements[measurements==0] <- 0
        table <- cbind(table,as.data.table(measurements))
    } else {
        table <- fread(file,header=TRUE,select=c(1:4,extra,columns))
        setnames(table,c("id","chrom","start","end",if(assay=="PC1") "gene" else "IR",samples))
    }
    stopifnot(!anyDuplicated(table$id), !anyDuplicated(table,by=c("chrom","start","end")),
              !anyNA(table[,..samples]),all(table$end>table$start))
    table[,autosome := chrom %in% paste0("chr",1:19)]
    table
}
p13 <- read_homer(file.path(paper,"P13_compartments.txt"),"PC1")
print(p13[1])
print(p13[,.(bins=.N),by=autosome])

# 31a2.2  Fit the P13 comparison in full before repeating it
# HOMER's generated R block treats the six measurements as continuous.
# The genotype coefficient is mutant minus control. Each fit borrows
# information about residual variation only from its own input rows.
# Use the same complete family to adjust the raw probabilities.
measurements <- as.matrix(p13[,..samples])
model <- lmFit(measurements,design)
moderated <- eBayes(model)
p <- moderated$p.value[,"genotypemut"]
q <- p.adjust(p,"BH")
cat("First P13 PC1 change",moderated$coefficients[1,"genotypemut"],
    "raw P",p[1],"adjusted P",q[1],"\n")
print(table(autosome=p13$autosome,significant=q<.05))

# 31a2.3  Keep the displayed precision and the unrounded estimates
# Decimal text can leave a signed residue for equal sums of the six
# values. Record the exact comparison using thousandths of a PC1 unit
# or millionths of an inclusion ratio. A tie has no biological direction.
paper_precision <- function(x) {
    text <- ifelse(abs(x)<1e-4,sprintf("%.2E",x),sprintf("%.9f",x))
    as.numeric(text)
}
summarize_homer <- function(measured,assay,age,edition,path,fit=NULL) {
    y <- as.matrix(measured[,..samples])
    if (is.null(fit)) fit <- eBayes(lmFit(y,design))
    scale <- if (assay=="PC1") 1e3 else 1e6
    rounded <- round(scale*y)
    stopifnot(max(abs(y-rounded/scale))<1e-11)
    numerator <- rowSums(rounded[,4:6])-rowSums(rounded[,1:3])
    estimates <- copy(measured)
    estimates[,shift := numerator/(3*scale)]
    estimates[,coefficient := fit$coefficients[,"genotypemut"]]
    estimates[,residual_variance := fit$sigma^2]
    estimates[,posterior_variance := fit$s2.post]
    estimates[,df := fit$df.total]
    estimates[,moderated_t := fit$t[,"genotypemut"]]
    estimates[,p := fit$p.value[,"genotypemut"]]
    estimates[,q := p.adjust(p,"BH")]
    estimates[,difference_print := paper_precision(coefficient)]
    estimates[,p_print := paper_precision(p)]
    estimates[,q_print := paper_precision(q)]
    # In the adult IR transfer, positive values below 10^-4 were
    # carried through as scientific notation with the original digits.
    if (edition=="paper" && assay=="IR" && age=="adult") {
        estimates[coefficient>0 & coefficient<1e-4,difference_print := coefficient]
        estimates[p<1e-4,p_print := p]
    }
    estimates[,call := q<.05 & (assay=="PC1" | abs(shift)>=.1)]
    estimates[,printed_call := q_print<.05 & (assay=="PC1" | abs(difference_print)>=.1)]
    stopifnot(!any(estimates$call & numerator==0))
    info <- estimates[,.(edition,age,assay,rows=.N,autosomes=sum(autosome),
        exact_ties=sum(shift==0),zero_variance=sum(residual_variance==0),called=sum(call),
        rounding_switches=sum(printed_call!=call),prior_df=fit$df.prior,
        prior_variance=fit$s2.prior,source=path,sha256=digest::digest(file=path,algo="sha256"))]
    saveRDS(estimates,file.path(out,paste(edition,age,paste0(assay,".rds"),sep="_")))
    info
}
results <- list()
results$early <- summarize_homer(p13,"PC1","P13","paper",file.path(paper,"P13_compartments.txt"),moderated)
for (age in c("adult","P13")) for (assay in c("PC1","IR")) {
    if (!(assay=="PC1" && age=="P13")) {
        file <- if (assay=="PC1") "adult_compartments.txt" else
                  paste0(if (age=="adult") "Adult" else "P13",".diff.tad.txt")
        path <- file.path(paper,file)
        input <- read_homer(path,assay)
        results[[paste("paper",age,assay)]] <- summarize_homer(input,assay,age,"paper",path)
        if (age=="adult" && assay=="PC1") {
            idx <- match(input$id,adult_tracks$locations$id)
            fixed_width <- copy(input)
            fixed_width[,(samples) := as.data.table(adult_tracks$bed[idx,,drop=FALSE])]
            results$width <- summarize_homer(fixed_width,assay,age,"bed",path)
        }
    }
    # A similar name in the retained mariner project need not identify
    # the paper version. Fit that file separately and compare by full key.
    directory <- if (age=="P13") "new" else if (assay=="PC1") "late/diffPC" else "late/diffTAD"
    path <- file.path(earlier,directory,if(assay=="PC1") "all_PC1.txt" else "BAP1.tad.scores.txt")
    input <- read_homer(path,assay)
    results[[paste("mariner",age,assay)]] <- summarize_homer(input,assay,age,"mariner",path)
}
models <- rbindlist(results)
print(models[,.(edition,age,assay,rows,exact_ties,called,rounding_switches)])
write_precise(models,file.path(out,"models.tsv"))
cat("Saved the complete fits and their separate variance estimates in",out,"\n")
