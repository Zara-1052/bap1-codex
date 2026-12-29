# 62_mixture_critique/section_62f_missing_profiles.R
# How much unobserved DNA or unequal recovery is enough to fit the two arm means?
# Unit    An A/B pair of class means and held-out genotype effects.
# Inputs  62c profiles and pools at their original twelve-digit model boundary.
# Outputs 62_mixture_critique/tables/{missing_profiles.tsv.gz,recovery_ratios.tsv,measurement_sensitivity.tsv}.
# From research/R in mariner_env run   Rscript 62_mixture_critique/section_62f_missing_profiles.R

source("62_mixture_critique/dna_inputs.R")
source("62_mixture_critique/chromosome_resampling.R")
source("62_mixture_critique/unknown_profiles.R")
atlas <- model_table("profiles_model.tsv")
pools <- model_table("pools_model.tsv")
groups <- list(shared7=seven,shared12=twelve)
settings <- expand.grid(side=c("either","ctrl","mut","bounded"),tolerance=c(0,1),
  offset_cap=c(100,1,0),tv_limit=c(1,.3,.15),granule_floor=c(0,.7),stringsAsFactors=FALSE)

# 1. Pool measurements within arm and age. Preserve the compensated
# summation used for the original grouped means near tied LP vertices.
group_mean <- function(x) {
  total <- residual <- 0
  for (value in x) {
    adjusted <- value-residual
    next_value <- total+adjusted
    residual <- (next_value-total)-adjusted
    total <- next_value
  }
  total/length(x)
}
fold_profiles <- function(name,code) {
  use <- function(d) d$spec==name & (code=="mean" | d$screen==code)
  reference <- atlas[use(atlas),]
  d <- pools[use(pools),]
  profile <- vapply(c("A","B"),function(group) {
    vapply(groups[[name]],function(cell)
      group_mean(reference$mean[reference$arm==group & reference$cell==cell]),0)
  },numeric(length(groups[[name]])))
  rownames(profile) <- groups[[name]]
  assay <- function(age,field) vapply(c("A","B"),function(group)
    group_mean(d[[field]][d$age==age & d$arm==group]),0)
  change <- assay("adult","change")
  control <- rbind(assay("P12","ctrl"),assay("adult","ctrl"))
  stopifnot(all(control[2,]>=control[1,]))
  list(m=profile,change=change,control=control)
}
first <- fold_profiles("shared7","mean")
print(first)
print(missing_material(first$m,first$change,first$control,0,100,1,0,"either"))

# 2. Give each genotype a potentially distinct unknown component. The
# optimal value is a lower bound for the larger of the two missing fractions.
missing <- odds <- sensitivity <- list()
for (name in names(groups)) for (code in c("mean",screens)) {
  d <- fold_profiles(name,code)
  label <- data.frame(spec=name,screen=code)
  for (k in seq_len(nrow(settings))) {
    plan <- settings[k,]
    result <- missing_material(d$m,d$change,d$control,plan$granule_floor,plan$offset_cap,
                               plan$tv_limit,plan$tolerance,plan$side)
    missing[[length(missing)+1L]] <- data.frame(label,plan,result,row.names=NULL)
  }

  # 3. Ask how different class recovery would have to be between
  # panels. A second analysis adds the measured P12 control as a source.
  contrast <- unname(d$change["B"]-d$change["A"])
  options <- list(cells=d$m,cells_P12=rbind(d$m,P12=d$control[1,]))
  for (source in names(options)) for (tolerance in c(0,1,3,5)) {
    m <- options[[source]]
    target <- max(0,contrast-2*tolerance)
    R <- required_odds(m,target)
    row <- data.frame(label,mixture=source,tolerance=tolerance,target=target,needed_R=R,
      base=allowed_span(m,1),span_at_1_25=allowed_span(m,1.25),span_at_2=allowed_span(m,2),
      span_at_4=allowed_span(m,4))
    if (is.finite(R)) for (g in c("ctrl","mut")) {
      sign <- if (g=="ctrl") 1 else -1
      fit <- highest_difference(sign*m,R)
      row[[paste0(g,"_class_1")]] <- rownames(m)[fit["i"]]
      row[[paste0(g,"_class_2")]] <- rownames(m)[fit["j"]]
      row[[paste0(g,"_arm_A_class1")]] <- fit["p"]
      row[[paste0(g,"_arm_B_class1")]] <- fit["q"]
      row[[paste0(g,"_extreme_d")]] <- sign*fit["value"]
    }
    odds[[length(odds)+1L]] <- row
  }

  # 4. Alternatively, permit a bounded assay error. Its necessary
  # minimum scales with the part of the contrast that remains unexplained.
  span <- diff(range(d$m[,1]-d$m[,2]))
  for (tv in c(1,.5,.3,.2,.1,0)) {
    gap <- max(0,contrast-tv*span)
    sensitivity[[length(sensitivity)+1L]] <- data.frame(label,tv_cap=tv,residual=gap,
      reference_error_per_arm=if (tv>0) gap/(4*tv) else NA_real_,
      observed_error_per_effect=gap/2,recovery_ratio_per_group=((1+gap/400)/(1-gap/400))^2,
      recovery_ratio_mutant_only=((1+gap/200)/(1-gap/200))^2)
  }
  cat(name,code,"observed",contrast,"common-profile range",span,"\n")
}
missing <- as.data.frame(data.table::rbindlist(missing,use.names=TRUE,fill=TRUE))
print(with(missing,table(spec,success)))
write_precise(missing,file.path(out,"missing_profiles.tsv.gz"))
write_precise(as.data.frame(data.table::rbindlist(odds,use.names=TRUE,fill=TRUE)),file.path(out,"recovery_ratios.tsv"))
write_precise(do.call(rbind,sensitivity),file.path(out,"measurement_sensitivity.tsv"))
cat(nrow(missing),"feasibility tests saved to",out,"\n")
