# 62_mixture_critique/section_62q_matched_profiles.R
# Does the mature mixture discrepancy persist after matching regulatory features?
# Unit    One exact shared dyad, then a window with its original fixed matching weight.
# Inputs  Chapter 55 assignments and weights, 62a,b laboratory and atlas data, 62l P7/P21 calls.
# Outputs 62_mixture_critique/tables/matched_reference*.tsv, matched_weights.rds and matched_draws.rds.
# From research/R in mariner_env run   Rscript 62_mixture_critique/section_62q_matched_profiles.R

source("62_mixture_critique/dna_inputs.R")
source("62_mixture_critique/chromosome_resampling.R")
source("62_mixture_critique/joint_limits.R")
regulatory <- Sys.getenv("DNA_REGULATORY","55_regulatory/tables")
# Optional arithmetic-order replay replaces only files present in this
# separate directory. Print every resolved path for the audit.
ordered <- Sys.getenv("BAP1_REG_ORDER","")
regulatory_file <- function(name) {
  file <- file.path(regulatory,name)
  if (nzchar(ordered) && file.exists(file.path(ordered,name))) file <- file.path(ordered,name)
  cat("Regulatory input",file,"\n")
  file
}
matched_out <- Sys.getenv("DNA_MATCH_OUTPUT",out)
dir.create(matched_out,recursive=TRUE,showWarnings=FALSE)
q <- readRDS(file.path(out,"windows.rds"))
dyads <- readRDS(file.path(out,"dyads.rds"))
libraries <- read.delim(file.path(out,"libraries.tsv"))
atlas <- readRDS(file.path(out,"atlas.rds"))
young <- readRDS(file.path(out,"laas_selected.rds"))$counts
lab <- readRDS(file.path(out,"lab_means.rds"))
draws <- chromosome_draws(seed=273817L)
saveRDS(draws,file.path(matched_out,"matched_draws.rds"))
designs <- data.frame(mode=c("core","common","common","ub"),model=c("calibrated","normal","full","rise"))

# 1. Join only the KR versus Ac comparison and the upward ubiquitin
# comparison. Site IDs are zero-based positions in the sorted 62a grid.
# Reproduce the 11-significant-digit text boundary of the latter study.
path <- regulatory_file("gain_quadratic_main_weights.rds")
weights <- if (file.exists(path)) readRDS(path) else read_parquet(sub("[.]rds$",".parquet",path))
weights <- weights[weights$contrast=="KR_vs_Ac",]
ub <- read.delim(regulatory_file("upward_ub_weights.tsv.gz"))
stopifnot(all(ub$chrom==paste0("chr",q$chrom[ub$site+1L])),all(ub$start==q$start[ub$site+1L]))
# Historical eleven-digit weights were parsed by pandas. Preserve this
# text conversion before calculating the chromosome totals.
pd <- reticulate::import("pandas",convert=FALSE)
text <- paste(c("weight",sprintf("%.11g",ub$weight)),collapse="\n")
stream <- reticulate::import("io",convert=FALSE)$StringIO(text)
ub$weight <- reticulate::py_to_r(pd$read_csv(stream))$weight
ub$mode <- "ub"
ub$model <- "rise"
ub$case <- ub$arm=="case"
fields <- c("early","adult","test_sex","direction","site","case","weight","model","mode")
weights <- rbind(weights[fields],ub[fields])
stopifnot(!anyDuplicated(weights[c(fields[1:5],"mode","model")]),all(weights$direction=="gain"))
saveRDS(weights,file.path(matched_out,"matched_weights.rds"))

# 2. Check the baseline effect before excluding incompletely measured
# windows. The test always uses the other suffix and adult batch.
main <- read.delim(regulatory_file("gain_quadratic_main_assignments.tsv.gz"))
other <- read.delim(regulatory_file("geography_screens.tsv.gz"))
other <- subset(other,scope=="rise" & model=="Ub")
other$mode <- "ub"
other$model <- "rise"
labels <- c("early","adult","test_sex","mode","model","arm",
            "total_P12_ctrl","total_adult_ctrl","total_adult")
prior <- rbind(main[main$contrast=="KR_vs_Ac",labels],other[labels])
for (field in labels[7:9]) prior[[field]] <- as.numeric(sprintf("%.11g",prior[[field]]))
stopifnot(!anyDuplicated(prior[labels[1:6]]))
assignments <- list()
for (k in seq_len(nrow(designs))) {
  design <- designs[k,]
  selections <- list()
  for (e in 1:2) for (a in 1:2) for (sex in c("F","M")) {
    code <- paste0(e,a)
    sex_col <- match(sex,c("F","M"))
    cols <- c(screen_pools(libraries,code,"P12","control")[sex_col],
              screen_pools(libraries,code,"P12","mutant")[sex_col],
              screen_pools(libraries,code,"adult","control")[sex_col],
              screen_pools(libraries,code,"adult","mutant")[sex_col])
    selected <- function(x) x$mode==design$mode & x$model==design$model & x$early==e &
                            x$adult==a & x$test_sex==sex
    u <- weights[selected(weights),]
    old <- prior[selected(prior),]
    stopifnot(nrow(u)>0,min(u$weight)>0)
    arms <- list()
    for (group in c("KR","Ac")) {
      first <- group=="KR"
      z <- u[u$case==first,]
      index <- z$site+1L
      row <- old[old$arm==if (first) "case" else "other",]
      stopifnot(all(q[[paste0("gain",code)]][index]),all(q$arm[index]==if (first) "A" else "B"),
                abs(sum(z$weight)-1)<1e-8,nrow(row)==1L)
      levels <- as.numeric(crossprod(z$weight,lab[index,cols]))
      difference <- c(levels[1]-row$total_P12_ctrl,levels[3]-row$total_adult_ctrl,
                      levels[4]-levels[3]-row$total_adult)
      stopifnot(max(abs(difference))<1e-5)
      arms[[group]] <- list(index=index,weight=z$weight)
    }
    tag <- data.frame(suffix=e,screen_batch=a,held_sex=sex,held_batch=3L-a)
    selections[[length(selections)+1L]] <- list(tag=tag,columns=cols,arms=arms)
  }
  assignments[[k]] <- selections
}

# 3. Intersect exact site support, retaining every supported window at
# its original weight. Normalize by the mass remaining in each resample.
calls <- measured_percent(dyads$modified,dyads$depth)
mature <- measured_percent(atlas$modified,atlas$depth)
bs <- measured_percent(young[,,"modified"],young[,,"depth"])
levels <- results <- fold_estimates <- list()
for (n in c(7,12)) for (include in c(FALSE,TRUE)) {
  y <- cbind(calls,mature[,seq_len(n)])
  if (include) y <- cbind(y,bs)
  valid <- rowSums(!is.finite(y))==0L
  if (include) valid <- valid & rowSums(young[,,"depth"]>=5L)==2L
  data <- window_means(dyads$index,y,valid)
  for (k in seq_len(nrow(designs))) {
    meta <- data.frame(mature=n,early_refs=include,designs[k,],row.names=NULL)
    profiles <- list()
    for (selection in assignments[[k]]) {
      columns <- c(selection$columns,17:ncol(y))
      tag <- data.frame(meta,selection$tag)
      means <- list()
      for (name in c("KR","Ac")) {
        arm <- selection$arms[[name]]
        good <- data$n[arm$index]>0
        index <- arm$index[good]
        w <- arm$weight[good]
        z <- data$means[index,columns]
        colnames(z)[1:4] <- c("P12_C","P12_M","adult_C","adult_M")
        sampled <- chromosome_means(q$chrom[index],z,draws,w)
        means[[name]] <- sampled$means
        levels[[length(levels)+1L]] <- data.frame(tag,arm=name,mass=sum(w),windows=length(index),
          effective=sum(w)^2/sum(w*w),dyads=sum(data$n[index]),t(sampled$means[1,]))
      }

      # 4. Each assignment may choose its own best pair of reference
      # mixtures. Within that assignment both arms must share the weights.
      first <- means$KR
      second <- means$Ac
      difference <- first-second
      ref <- difference[,-(1:4)]
      if (include) ref <- cbind(ref,P12_C=difference[,"P12_C"])
      span <- row_span(ref)
      contrast <- difference[,"adult_C"]-difference[,"adult_M"]
      estimates <- cbind(KR=first[,"adult_M"]-first[,"adult_C"],Ac=second[,"adult_M"]-second[,"adult_C"],
        Ac_minus_KR=contrast,control_KR_minus_Ac=difference[,"adult_C"],range=span,excess=contrast-span)
      stopifnot(max(abs(estimates[,"Ac"]-estimates[,"KR"]-contrast))<1e-8)
      profiles[[length(profiles)+1L]] <- estimates
      fold_estimates[[length(fold_estimates)+1L]] <- data.frame(tag,
        highest=colnames(ref)[which.max(ref[1,])],lowest=colnames(ref)[which.min(ref[1,])],t(estimates[1,]))
    }
    average <- Reduce("+",profiles)/length(profiles)
    original <- do.call(rbind,lapply(profiles,function(x) x[1,]))
    ci <- t(apply(average,2,interval))
    results[[length(results)+1L]] <- data.frame(meta,term=colnames(average),mean=average[1,],
      lo=ci[,1],hi=ci[,2],smallest=apply(original,2,min),largest=apply(original,2,max),row.names=NULL)
    cat(n,"classes, early",include,designs$mode[k],designs$model[k],"excess",average[1,"excess"],"\n")
  }
}
write_precise(as.data.frame(data.table::rbindlist(levels,fill=TRUE,use.names=TRUE)),
              file.path(matched_out,"matched_reference_levels.tsv"))
write_precise(do.call(rbind,fold_estimates),file.path(matched_out,"matched_reference_screens.tsv"))
write_precise(do.call(rbind,results),file.path(matched_out,"matched_reference.tsv"))
cat("Saved all 16 matching and reference combinations to",matched_out,"\n")
