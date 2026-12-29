# 29_coding/section_29c21_gene_prediction.R
# Does lower adult H3K27me1 predict higher H3K27me3 across whole genes?
# Unit    An eligible gene or RefSeq union measured under a specific model, scored once per held-out chromosome.
# Inputs  29c13 model estimates, 29c14b split measurements and 29c19 group definitions.
# Outputs 29_coding/tables/ coding_methyl associations, chromosome omissions and response rates.
# From research/R in mariner_env run
# Rscript 29_coding/section_29c21_gene_prediction.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_comparisons.R")
source("29_polycomb/event_rates.R")
out <- coding_tables
primary <- readRDS(file.path(out,"coding_model_inputs.rds"))
cat("Chromosome generator",reticulate::py_config()$python,"NumPy",
    reticulate::import("numpy")[["__version__"]],"\n")
if (Sys.getenv("BAP1_BLOCK_LOG","historical")=="native") {
  primary <- fread(file.path(out,"coding_methyl_forms.tsv.gz"),na.strings="NA")
  out <- file.path(out,"native")
  dir.create(out,showWarnings=FALSE)
}
models <- fread(file.path(out,"coding_me1_overview.tsv"))$model
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 29c21.1  Predict the adult trimethylation effect on a held-out chromosome ----
# The reference for prediction is the training-chromosome mean. A
# small out-of-sample R2 can coexist with a very precisely measured
# gene-level correlation. Keep the predictions for each gene.
complete <- primary[is.finite(me1) & is.finite(adult)]
example <- gene_association(complete$me1,complete$adult,complete$chrom)
print(example$summary)
print(example$folds[1:3])
write_precise(cbind(complete[,.(id,name,chrom,me1,adult)],predicted=example$prediction,baseline=example$baseline),
              file.path(out,"held_chromosome_predictions.tsv.gz"))

# 29c21.2  An alternative question asks about sign and FDR decisions ----
# Include both quartile boundaries. The low-me1 arm is the numerator.
# If either arm has no events, leave ratio uncertainty undefined.
quartile_rates <- function(d,predictor,scope) {
  keep <- is.finite(d[[predictor]]) & is.finite(d$adult)
  x <- d[keep]
  cut <- quantile(x[[predictor]],c(.25,.75),names=FALSE)
  use <- x[[predictor]]<=cut[1L] | x[[predictor]]>=cut[2L]
  z <- x[use]
  lower <- z[[predictor]]<=cut[1L]
  present <- is.finite(z$q_adult)
  events <- list(positive=z$adult>0,negative=z$adult<0,above_half=z$adult>.5,below_half=z$adult< -.5,
                 gain=present & z$q_adult<.05 & z$adult>0,loss=present & z$q_adult<.05 & z$adult<0)
  header <- data.table(predictor=predictor,outcome="adult",fitted=nrow(x),lower_cut=cut[1],upper_cut=cut[2],
     lower_effect=mean(z$adult[lower]),upper_effect=mean(z$adult[!lower]),n_q_lower=sum(lower & present),
     n_q_upper=sum(!lower & present))
  draws <- chromosome_draws(z$chrom,551944L,10000L)
  result <- rbindlist(lapply(names(events),function(term) {
    row <- event_comparison(z$chrom,lower,events[[term]],term,scope,draws)
    if (min(row$events_case,row$events_other)==0L) row$rr_lo <- row$rr_hi <- NA_real_
    cbind(header,row)
  }))
  list(rates=result,members=data.table(id=z$id,low=lower,me1_score=z[[predictor]],adult=z$adult))
}
print(quartile_rates(primary,"me1","all")$rates[,.(endpoint,n_case,n_other,case_rate,other_rate,rr)] )

# 29c21.3  Repeat in prespecified populations and in the two control halves ----
# An RNA outcome requires a compatible vM10 assignment in addition
# to model availability. The RefSeq alternative has its own universe.
compare_panel <- function(model) {
  if (model==primary_model) d <- primary else {
    first <- gene_table("me1",model)
    second <- gene_table("adult",model)
    stopifnot(identical(first$id,second$id))
    d <- first[,!c("model","logFC","p","q")]
    d[,me1:=first$logFC]
    d[,adult:=second$logFC]
    d[,q_adult:=second$q]
  }
  if (startsWith(model,"ref_")) {
    panels <- list(all=rep(TRUE,nrow(d)),coding=d$coding_member,nr_only=d$nr_only)
  } else {
    panels <- gene_populations(d)
    panels <- panels[!grepl("long_expressed_(effect|unresolved)",names(panels))]
    if (model!=primary_model) panels <- panels[c("all","expressed","long_expressed","in701")]
  }
  tests <- list(c("me1","adult"))
  if (model==primary_model) tests <- c(tests,list(
    c("me1_delta_A","me1_delta_B"),c("adult_delta_A","adult_delta_B"),
    c("early_delta_A","early_delta_B"),c("me1_delta_A","adult_delta_B"),
    c("me1_delta_B","adult_delta_A"),c("early","adult"),c("early","me1"),
    c("me1","adult_lfc"),c("adult","adult_lfc"),
    c("me1","interaction_lfc"),c("adult","interaction_lfc")))
  estimates <- omissions <- events <- ids <- list()
  for (scope in names(panels)) {
    g <- d[panels[[scope]]]
    for (pair in tests) {
      left <- pair[1L]
      right <- pair[2L]
      selected <- if (endsWith(right,"_lfc")) g[paired_rna==TRUE] else g
      use <- is.finite(selected[[left]]) & is.finite(selected[[right]])
      x <- selected[use]
      if (nrow(x)<100L) stop("Insufficient support in ",model," ",scope," ",left," ",right)
      result <- gene_association(x[[left]],x[[right]],x$chrom)
      info <- data.table(model=model,group=scope,predictor=left,outcome=right,n_input=nrow(selected))
      key <- paste(scope,left,right)
      estimates[[key]] <- cbind(info,result$summary)
      omissions[[key]] <- cbind(info,result$folds[,!"pearson"][,!"rho"])
    }
    if (model==primary_model && scope %in% c("all","expressed","long_expressed","in701")) {
      for (left in c("me1","me1_delta_A","me1_delta_B")) {
        event <- quartile_rates(g,left,scope)
        events[[paste(scope,left)]] <- event$rates
        ids[[paste(scope,left)]] <- event$members
      }
    }
    if (model=="ref_raw_map30_depth_main" && scope %in% c("all","coding")) {
      event <- quartile_rates(g,"me1",paste0("historical_",scope))
      events[[scope]] <- event$rates
      ids[[scope]] <- event$members
    }
  }
  cat(model,length(estimates),"comparisons\n")
  list(summary=rbindlist(estimates),deleted=rbindlist(omissions),events=rbindlist(events),ids=ids)
}
# Each comparison regenerates the same chromosome assignments for
# identically ordered chromosome labels.
results <- parallel::mclapply(models,compare_panel,mc.cores=workers)
failed <- which(!vapply(results,is.list,TRUE))
if (length(failed)) stop(models[failed[1]]," ",results[[failed[1]]])
summary <- rbindlist(lapply(results,"[[","summary"))
omissions <- rbindlist(lapply(results,"[[","deleted"))
events <- rbindlist(lapply(results,"[[","events"))
saveRDS(setNames(lapply(results,"[[","ids"),models),file.path(out,"tail_membership.rds"))
write_precise(summary,file.path(out,"coding_methyl_associations.tsv"))
write_precise(omissions,file.path(out,"coding_methyl_omissions.tsv.gz"))
write_precise(events,file.path(out,"coding_methyl_rates.tsv"))
cat("Saved",nrow(summary),"associations,",nrow(omissions),"omissions and",nrow(events),"rates in",out,"\n")
