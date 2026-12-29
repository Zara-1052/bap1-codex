# 65_gst_runs/section_65gc01_age_models.R
# How much of the adult–young GST difference can be distinguished from sequencing date?
# Unit    A DiffBind interval measured across libraries of one genotype.
# Inputs  65ga03 recovered integers, 65ga06 sample key and three laboratory exports.
# Outputs 65_gst_runs/tables/age_models/{ctrl,mut}/ interval keys, six primary
#         fits and three independent refits with library labels and exposures.
# From research/R in diffbind on EC2 run   Rscript 65_gst_runs/section_65gc01_age_models.R

suppressPackageStartupMessages(library(DESeq2))
source("65_gst_runs/input_tables.R")
source("65_gst_runs/negative_binomial.R")
genotypes <- strsplit(Sys.getenv("GST_GENOTYPE","ctrl,mut"),",",fixed=TRUE)[[1]]
stopifnot(all(genotypes %in% c("ctrl","mut")))
all_fits <- c("M0","M1","A","B","C","D","verify_M0","verify_B","verify_C")
selected <- strsplit(Sys.getenv("GST_AGE_FITS",paste(all_fits,collapse=",")),",",fixed=TRUE)[[1]]
stopifnot(length(selected)>0,!anyDuplicated(selected),all(selected %in% all_fits))
samples <- read_gst("age_samples.tsv")
print(with(samples,table(genotype,age,run)))
cat("DESeq2",as.character(packageVersion("DESeq2")),"\n")

# 1. Verify that the laboratory calls and unfiltered normalized
# counts describe exactly the same windows. The release expresses
# young minus adult. Orient both fits and calls to adult minus young.
for (genotype in genotypes) {
  folder <- file.path(run_tables,"age_models",genotype)
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  version <- paste0("age",genotype)
  rec <- read_gst(paste0("raw_",version,".rds"))
  lab <- read_results(version)
  d <- samples[samples$genotype==genotype,]
  raw <- rec$raw
  stopifnot(identical(colnames(raw),d$column),nrow(lab)==nrow(raw))
  j <- match(peak_key(rec$interval),peak_key(lab))
  if (anyNA(j)) {print(head(rec$interval[is.na(j),]));stop("Unmatched age interval")}
  lab <- lab[j,]
  sign_agree <- sign(lab$Fold)==sign(lab$Conc_adult-lab$Conc_young)
  adult_fold <- if (mean(sign_agree)>.5) lab$Fold else -lab$Fold
  calls <- ifelse(lab$FDR<threshold,sign(adult_fold),0L)
  print(table(calls))
  stopifnot(all(sign(adult_fold[calls!=0])==sign(lab$Conc_adult[calls!=0]-lab$Conc_young[calls!=0])))
  keys <- data.frame(rec$interval,exported_row=j,adult_fold,call=calls,p=lab$p.value,q=lab$FDR)
  if (length(selected)==length(all_fits)) {
    saveRDS(keys,file.path(folder,"regions.rds"))
  } else {
    stopifnot(identical(keys,readRDS(file.path(folder,"regions.rds"))))
  }
  exposure <- 1/d$diffbind_factor
  exposure <- exposure/mean(exposure)
  metadata <- data.frame(row.names=d$column,run=factor(d$run),
       age=factor(d$age,levels=c("young","adult")))
  print(metadata)

  # 2. Only the April run includes both ages. First recover the lab
  # analysis with all dates pooled. Then add run to the design while
  # holding the same count matrix and size factors fixed.
  for (id in intersect(c("M0","M1"),selected)) {
    formula <- if (id=="M0") ~age else ~run+age
    print(model.matrix(formula,metadata))
    fit <- gst_wald(raw,metadata,formula,c("age","adult","young"),exposure)
    estimate <- fit$counts
    cat(genotype,id,"calls",sum(estimate$call!=0),"with",sum(estimate$call!=calls),
       "label differences relative to the lab table\n")
    saveRDS(fit,file.path(folder,paste0(id,".rds")))
    rm(fit,estimate)
    invisible(gc())
  }

  # 3. A and D mix age and run. B compares adjacent developmental
  # days across dates. C compares adults across dates. Keep the size
  # factors from the full analysis even after selecting columns.
  sep_adult <- d$run==250917
  july_adult <- d$run==250724
  feb_young <- d$run==260226
  april_young <- d$run==260404 & d$age=="young"
  sides <- list(A=list(sep_adult,april_young),B=list(feb_young,april_young),
                C=list(sep_adult,july_adult),D=list(sep_adult,feb_young))
  for (id in intersect(names(sides),selected)) {
    positive <- sides[[id]][[1]]
    negative <- sides[[id]][[2]]
    use <- positive | negative
    stopifnot(!any(positive & negative))
    group <- factor(ifelse(positive[use],"pos","neg"),levels=c("neg","pos"))
    sub <- data.frame(row.names=d$column[use],grp=group)
    fit <- gst_wald(raw[,use],sub,~grp,c("grp","pos","neg"),exposure[use])
    cat(genotype,id,"calls",sum(fit$counts$call!=0),"\n")
    saveRDS(fit,file.path(folder,paste0(id,".rds")))
    rm(fit)
    invisible(gc())
  }

  # 4. The second analysis independently recovered the size factors
  # from the CSV in R and used the complete DESeq driver. Preserve
  # that branch separately, including uncentered relative exposures.
  normalized <- read.csv(table_file(version,TRUE),row.names=1,check.names=FALSE)
  stopifnot(identical(peak_key(normalized),peak_key(rec$interval)))
  step <- vapply(normalized[d$column],function(x) min(x[x>0]),0)
  stopifnot(max(abs(sweep(raw,2,step,"*")-as.matrix(normalized[d$column])))<1e-6)
  for (id in sub("^verify_","",grep("^verify_",selected,value=TRUE))) {
    use <- switch(id,M0=rep(TRUE,nrow(d)),B=feb_young | april_young,C=sep_adult | july_adult)
    lev <- switch(id,M0=c("young","adult"),B=c("260404","260226"),C=c("250724","250917"))
    condition <- if (id=="M0") d$age else as.character(d$run)
    sub <- data.frame(row.names=d$column[use],grp=factor(condition[use],levels=lev))
    fit <- gst_wald(raw[,use],sub,~grp,c("grp",lev[2],lev[1]),1/step[use],driver="DESeq")
    cat("Independent",genotype,id,"calls",sum(fit$counts$call!=0),"\n")
    saveRDS(fit,file.path(folder,paste0("verify_",id,".rds")))
    rm(fit)
    invisible(gc())
  }
  cat("Saved",length(selected),"age and run fits to",folder,"\n")
}
print(sessionInfo())
