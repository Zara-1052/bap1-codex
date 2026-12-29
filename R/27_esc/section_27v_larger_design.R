# 27_esc/section_27v_larger_design.R
# Which planned genotype comparisons require unmeasured profiles?
# Unit: one registered profile and one planned comparison. This section
# records the limits of the original collection. Only the EV subset has
# retained measurements. Other arms require their own 27d2 assignments.
# Inputs: 27a roster, 27i, 27m, optional 27d2 species.rds per extra SRR.
# Outputs: tables/planned/ availability, unsupported designs and any
# explicitly measured additional panels, separated by cohort size.
# Working directory: research/R
# Rscript 27_esc/section_27v_larger_design.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("27_esc/esc_panels.R")
source("27_esc/esc_assignments.R")
source("27_esc/esc_effects.R")
source("29_polycomb/overlap_weights.R")
source("27_esc/planned_esc.R")
root <- "27_esc/tables"
out <- file.path(root,"planned")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
staged <- Sys.getenv("BAP1_CONWAY_RUN")
roster <- fread(file.path(root,"sources/conway_libraries.tsv"),integer64="double")
phases <- c(ev=14L,first=29L,rescue=43L,aj=49L,all=61L)
retained <- fread(file.path(root,"species/assignment_totals.tsv"))[reference=="full"]
roster[,measured:=gsm %in% retained$gsm]
roster[,additional:=nzchar(staged) & file.exists(file.path(staged,"full",run_accession,"species.rds"))]
cases <- c("active_upper","intergenic_upper","active_all")
definitions <- c(cases,"active_calibrated","intergenic_all","clean_all")
plan <- data.table(width=c(50L,25L,100L,5L,50L,50L,50L),mode=c(rep("all",4L),"distinct","half_A","half_B"))

# 27v.1  Audit the cohort boundaries against the accession key ----
# Every proposed boundary includes the corresponding genotype inputs.
# The 49-profile stop contains all E14 backgrounds and no TCF2.2 lines.
coverage <- list()
for (p in names(phases)) {
  sample <- roster[step<phases[[p]]]
  if (p=="aj") stopifnot(all(sample$origin=="E14"),all(sample[step>=43L,cell] %in% c("aj","ajb")))
  stopifnot(all(sample$input_gsm %in% sample$gsm),nrow(sample)==phases[[p]])
  coverage[[p]] <- sample[,.(phase=p,requested=.N,available=sum(measured),
       missing=sum(!measured & !additional),last=tail(run_accession,1L))]
}
support <- rbindlist(coverage)
print(support)
write_precise(support,file.path(out,"collection_sizes.tsv"))
write_precise(roster[measured==FALSE,.(step,gsm,run_accession,cell,mark,rep,input_gsm,additional)],
              file.path(out,"unmeasured_profiles.tsv"))
ev <- larger_panel(roster[step<14L],staged,phase="ev")
example <- tryCatch(larger_design(ev,"local",1L),BalanceFailure=function(e)conditionMessage(e))
cat("What the larger adjustment would require",example,"\n")

# 27v.2  Evaluate complete profiles only ----
# The broader design adds H3K27ac measurements in non-vector WT and
# both KO clones, and non-vector WT trimethylation. Neither peak presence
# nor coverage in a different cell line replaces the unavailable counts.
for (p in support[phase!="ev" & missing==0L,phase]) {
  available <- roster[step<phases[[p]]]
  dir.create(file.path(out,p),showWarnings=FALSE)
  for (i in seq_len(nrow(plan))) {
    setup <- plan[i]
    panel <- larger_panel(available,staged,setup$width,setup$mode,phase=p)
    masks <- esc_choices(panel)
    primary <- setup$mode=="all"
    models <- if(primary) c("raw","local","input","initial") else c("local","input")
    if (primary && p %in% c("aj","all")) models <- c(models,"backgrounds")
    fits <- list()
    for (model in models) {
      compare <- if (!primary || model=="backgrounds") cases[1:2] else definitions
      for (scope in compare) {
        label <- data.table(phase=p,width=setup$width,mode=setup$mode,selection=scope,model)
        fit <- tryCatch(larger_fit(panel,masks[[scope]],model),BalanceFailure=function(e)e)
        if (inherits(fit,"BalanceFailure")) {
          fits[[paste(model,scope)]] <- list(reason=conditionMessage(fit))
          next
        }
        test <- list(all=rep(TRUE,nrow(panel$sites)))
        if (primary && setup$width==50L && model %in% c("local","input","backgrounds")) {
          test$previous_5 <- panel$sites$held
          test$other_14 <- !panel$sites$held
        }
        evaluations <- lapply(names(test),function(pop)
          tryCatch(compare_arms(panel,fit$weights,test[[pop]],label,pop),BalanceFailure=function(e)conditionMessage(e)))
        fits[[paste(model,scope)]] <- list(fit=fit,values=evaluations)
      }
    }
    saveRDS(fits,file.path(out,p,paste0(setup$width,"_",setup$mode,"_fits.rds")))
  }

  # 27v.3  Exchange selection, omit reference terms and censor repeats ----
  # A reverse-rescue comparison requires rescue measurements. For each
  # alternative, subtract the paired chromosome omissions of the named
  # baseline before forming a difference interval.
  panel <- larger_panel(available,staged,phase=p)
  saveRDS(panel,file.path(out,p,"panel.rds"))
  masks <- esc_choices(panel)
  keep <- fread(file.path(root,"telomeres/conway_trim_regions.tsv.gz"))$retained
  contrasts <- requests <- list()
  designs <- c("local","pooled","omit_reference",if(p!="first")"both_ub")
  profiles <- c("EV",if(p!="first")"rescue")
  for (scope in cases) {
    reference <- list()
    for (assignment in profiles) for (model in c(designs,if(scope=="active_all" && assignment=="EV")"no_ub")) {
      kinds <- if (model %in% c("pooled","omit_reference","no_ub")) "actual" else
                c("actual","exchange","baseline_replicates","perturbed_replicates")
      for (kind in kinds) {
        selection <- tryCatch(larger_fit(panel,masks[[scope]],model,assignment,kind,challenge=TRUE),
                              BalanceFailure=function(e)e)
        label <- paste(scope,assignment,model,kind)
        if (inherits(selection,"BalanceFailure")) {
          requests[[label]] <- conditionMessage(selection)
          next
        }
        sets <- list(all=rep(TRUE,nrow(masks)))
        if (assignment=="EV" && model %in% c("local","no_ub") && kind=="actual") sets$without_repeats <- keep
        for (area in names(sets)) {
          name <- paste(assignment,model,kind,area)
          result <- tryCatch(compare_planned(panel,selection$weights,sets[[area]],length(sets)==2L),
                             BalanceFailure=function(e)e)
          if (inherits(result,"BalanceFailure")) {
            requests[[paste(scope,name)]] <- conditionMessage(result)
            next
          }
          reference[[name]] <- result$estimates
          compared <- list(none=change_interval(result$estimates))
          controls <- c(actual=paste(assignment,model,"actual",area),local=paste(assignment,"local",kind,area),
                        EV=paste("EV",model,kind,area),all=paste(assignment,model,kind,"all"))
          if (kind!="actual") controls <- controls[names(controls)!="EV"]
          for (k in names(controls)) if (controls[[k]]!=name && !is.null(reference[[controls[[k]]]])) {
            compared[[k]] <- change_interval(result$estimates,reference[[controls[[k]]]])
          }
          requests[[paste(scope,name)]] <- list(selection=selection,result=result)
          contrasts[[paste(scope,name)]] <- cbind(scope,assignment,model,kind,area,
                                      rbindlist(compared,idcol="comparator"))
        }
      }
    }
  }
  saveRDS(requests,file.path(out,p,"comparison_inputs.rds"))
  if(length(contrasts)) write_precise(rbindlist(contrasts),file.path(out,p,"comparison_effects.tsv"))
}
cat("Saved the supported and missing cohorts in",out,"\n")
