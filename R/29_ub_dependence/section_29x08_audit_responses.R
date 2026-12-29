# 29_ub_dependence/section_29x08_audit_responses.R
# Can the difference of paired changes be recovered by starting from mean levels in each arm?
# Unit    one study, definition, fit, measurement and genotype contrast
# Inputs  29x03 diagnostics, 29x07 samples and the earlier numerical comparison
# Outputs 29_ub_dependence/tables/ cross_quality, exposure summaries, arm changes and direct effects
# From research/R in mariner_env run
# Rscript 29_ub_dependence/section_29x08_audit_responses.R

library(data.table)
setDTthreads(1L)
source("29_ub_dependence/site_definitions.R")
out <- exposure_root
panels <- setdiff(names(labels),"flat")
quality <- summaries <- estimates <- primary <- list()
fields <- c(four,"k_contrast_low","k_contrast_high","cross")

# 29x08.1  Reconcile accepted and unsupported assignments ----
# The amount comparison can fail the effective-size criterion.
# Report exactly the number supporting each pooled contrast.
for (name in panels) {
  prefix <- file.path(out,paste0("cross_",name,"_"))
  initial <- fread(paste0(prefix,"positions.tsv.gz"),dec=".")
  support <- fread(paste0(prefix,"support.tsv"),dec=".")
  failed <- fread(paste0(prefix,"unsupported.tsv"),dec=".")
  weights <- fread(paste0(prefix,"weights.tsv.gz"),dec=".")
  means <- fread(paste0(prefix,"means.tsv.gz"),dec=".")
  samples <- fread(paste0(prefix,"samples.tsv.gz"),dec=".")
  effects <- fread(paste0(prefix,"effects.tsv"),dec=".")
  stopifnot(all(support$converged),max(support$max_smd)<1e-6)
  plans <- split(support,by=c("definition","method"))
  for (q in plans) {
    scheme <- q$definition[1L]
    fit_name <- q$method[1L]
    total <- if (scheme=="split") 36L else 1L
    lost <- failed[method==fit_name & definition==scheme]
    stopifnot(nrow(q)+nrow(lost)==total,all(q$minimum_ess>=10))
    registered <- weights[definition==scheme & method==fit_name]
    stopifnot(identical(registered$landmark,initial$landmark),all(registered$usable_splits==nrow(q)))
    stamp <- data.table(panel=name,definition=scheme,model=fit_name)
    quality[[length(quality)+1L]] <- cbind(stamp,accepted=nrow(q),expected=total,n=nrow(initial),
          higher=sum(initial$positive),comparison=sum(!initial$positive),n_arms=q$n[1L],
          min_ess=min(q$minimum_ess),max_weight=max(q$maximum_weight),
          bfgs_refinements=sum(!q$bfgs_success,na.rm=TRUE),max_refined_gradient=max(0,q$final_gradient,na.rm=TRUE),
          max_smd=max(q$max_smd),arm0_avg=mean(q$n0),arm1_avg=mean(q$n1),
          arm2_avg=mean(q$n2),arm3_avg=mean(q$n3))
    z <- means[definition==scheme & method==fit_name]
    aggregate <- z[,c(lapply(.SD,mean),list(cross_min=min(cross),cross_max=max(cross))),
                   by=.(term=variable),.SDcols=fields]
    summaries[[length(summaries)+1L]] <- cbind(stamp,aggregate)
  }

  # 29x08.2  Average libraries first on the intended scale ----
  # The ratio panel stores unlogged weighted means. Take
  # logs before subtracting the two genotype averages.
  keys <- c("definition","fit","mode","scale")
  for (d in split(samples,by=keys)) {
    test <- d[1L,..keys]
    x <- as.matrix(d[,..four])
    if (test$scale=="ratio") x <- log2(x)
    changes <- list()
    for (age in c("P12","adult")) {
      first <- colMeans(x[d$stage==age & d$condition=="ctrl",])
      second <- colMeans(x[d$stage==age & d$condition=="mut",])
      delta <- second-first
      low <- delta[2L]-delta[1L]
      high <- delta[4L]-delta[3L]
      changes[[age]] <- c(lower_ub=unname(low),higher_ub=unname(high),interaction=unname(high-low))
      estimates[[length(estimates)+1L]] <- cbind(panel=name,test,stage=age,
                  as.data.table(as.list(delta)),as.data.table(as.list(changes[[age]])))
    }
    checked <- effects[test,on=keys][match(names(changes$P12),contrast)]
    delta <- cbind(changes$P12,changes$adult,changes$adult-changes$P12)
    stopifnot(max(abs(delta-as.matrix(checked[,.(early,adult,interaction)])))<1e-9)
    preferred <- if (labels[[name]]=="ub") "map30" else "plot"
    if (test$fit=="matched" && test$mode==preferred)
        primary[[length(primary)+1L]] <- checked[,names(effects),with=FALSE]
  }
}
table <- rbindlist(primary)
print(table[contrast=="interaction" & scale=="ratio",.(panel,definition,splits,early,adult,adult_low,adult_high)])
write_precise(rbindlist(quality),file.path(out,"cross_quality.tsv"))
write_precise(rbindlist(summaries),file.path(out,"cross_group_summaries.tsv"))
write_precise(rbindlist(estimates),file.path(out,"cross_group_changes.tsv"))
write_precise(table,file.path(out,"cross_direct.tsv"))
cat("Saved all support and independent reductions in",out,"\n")
