# 88_maturation/section_88m08_earlier_substitutions.R
# If younger DNA explains a change at the KR core, what does it predict farther away?
# Unit: a spatial change in percentage points and the fraction needed for a replacement.
# Inputs: 88m05 chromosome totals and 88m06 draws and omissions.
# Outputs: tables/younger_predictions.tsv and age_effects.tsv.
# Working directory: research/R
# Rscript 88_maturation/section_88m08_earlier_substitutions.R

suppressPackageStartupMessages(library(dplyr))
source("88_maturation/draw_profiles.R")
sums <- read_sums("cg")
draws <- load_mature("chromosome_draws")
sets <- read_mature("omitted_bounds") %>% filter(code=="cg",!omit,
                   support %in% c("lab","c1_depth5","c7_depth5","c12_depth5"))

# 1. Each source pair defines a trajectory. Return the observed
# mutant effect and the displacement toward the younger profile,
# averaged over assignments in the same chromosome sample.
contrast_pair <- function(y,young,mature) {
  observed <- rowMeans(y[,,"adult_M"]-y[,,"adult_C"])
  shift <- rowMeans(y[,,young]-y[,,mature])
  list(effect=observed,earlier=shift)
}
pairs <- list(c("P12_C","adult_C"),c("P7","Granule"),c("P21","Granule"),c("P7","P21"))
ages <- predictions <- list()
for (i in seq_len(nrow(sets))) {
  key <- sets[i,c("code","support","panel")]
  origin <- sums[sums$support==key$support & sums$panel==key$panel,]
  arms <- panels[[key$panel]]
  available <- if (key$support=="lab") pairs[1] else pairs
  profiles <- profile_draws(origin,arms,unique(c(lab_names,unlist(available))),draws)
  for (pair in available) {
    meta <- data.frame(key,young=pair[1],mature=pair[2])
    shift <- lapply(profiles,function(a) lapply(a,contrast_pair,young=pair[1],mature=pair[2]))
    for (arm in names(shift)) for (band in tests) {
      normal <- -shift[[arm]][[band]]$earlier
      ages[[length(ages)+1L]] <- data.frame(meta,arm,band,bootstrap_summary(normal))
    }

    # 2. Fit only on the first arm (KR or R_gain). The simple
    # substitution predicts the core exactly. With an additive offset,
    # the fraction is determined by core minus outer. This fits two
    # endpoints by construction and leaves the middle band to test.
    primary <- shift[[arms[1]]]
    for (method in c("core","core_outer")) {
      fraction <- primary[[method]]$effect/primary[[method]]$earlier
      offset <- if (method=="core") rep(0,length(fraction)) else
                primary$core$effect-fraction*primary$core$earlier
      outside <- mean(fraction[-1]<0 | fraction[-1]>1)
      for (arm in arms) for (band in names(bands)) {
        data <- shift[[arm]][[band]]
        prediction <- fraction*data$earlier+offset
        series <- list(fraction=fraction,offset=offset,observed=data$effect,
                       prediction=prediction,residual=data$effect-prediction)
        for (metric in names(series)) predictions[[length(predictions)+1L]] <-
          data.frame(meta,fit=method,arm,band,metric,outside,bootstrap_summary(series[[metric]]))
      }
    }
  }
}
prediction <- bind_rows(predictions)
print(filter(prediction,panel=="raw_U",support=="c1_depth5",young=="P21",
             arm=="KR",metric %in% c("prediction","residual")))
write_precise(prediction,file.path(mature_tables,"younger_predictions.tsv"))
write_precise(bind_rows(ages),file.path(mature_tables,"age_effects.tsv"))
cat("Saved",nrow(prediction),"substitution estimates in",mature_tables,"\n")
