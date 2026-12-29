# From research/R after replay_62_integrated.py   Rscript verification/rna/check_62s.R
source("verification/rna/integrated_checks.R")
z <- read62("observed_pairs_handoff.tsv")
checks <- list(integrated_table("observed_pairs.tsv","term",z),
               integrated_table("observed_pairs.tsv","term",z,raw=FALSE))
full <- read62("observed_pairs.tsv")
comparison <- compare_sheet(full,z,"62s R original handoff versus full precision",key="term",
                            atol=1e-9,rtol=1e-9,signed=names(z)[-1])
checks[[3]] <- comparison
source55 <- "../investigations/regulatory_dna/results"
fields <- c("early","adult","test_sex","arm","total_adult")
main <- read62("gain_quadratic_main_assignments.tsv.gz",source55)
ub <- read62("geography_screens.tsv.gz",source55)
selected <- rbind(data.frame(method="calibrated",subset(main,mode=="core" & model=="calibrated")[fields]),
                  data.frame(method="chromatin",subset(main,mode=="common" & model=="full")[fields]),
                  data.frame(method="local_ub",subset(ub,scope=="rise" & model=="Ub")[fields]))
expected <- with(selected,data.frame(method,early,screen_batch=adult,pair=paste0(test_sex,3-adult),
                 arm=c(case="KR",other="Ac",difference="KR_minus_Ac")[arm],handoff=total_adult))
windows <- read62("pool_windows.tsv")
checks[[4]] <- compare_sheet(windows[names(expected)],expected,"input DNA summaries",names(expected)[1:5],
                            signed="handoff")
evoc <- read62("estimates.tsv.gz","../investigations/evoc_strands/results")
em <- read62("effects.tsv.gz","../investigations/em_strands/results")
observed <- read62("pool_effects.tsv")
x <- subset(evoc,group=="gain" & rule=="each1" & term=="A" & contrast=="adult" & field %in% c("T","M","H"))
y <- subset(em,group=="gain" & coverage=="each1" & effect=="mut_minus_ctrl" & response=="strand_T" & term=="A")
slopes <- rbind(data.frame(term=paste0("evoc_slope_",x$field),x[pair_keys]),
                data.frame(term="em_slope_T",y[pair_keys]))
inputs <- do.call(rbind,lapply(pair_keys,function(pair) data.frame(term=slopes$term,pair,handoff=slopes[[pair]])))
checks[[5]] <- compare_sheet(subset(observed,grepl("slope",term))[names(inputs)],inputs,
                             "input strand slopes",c("term","pair"),signed="handoff")
raw <- read62("raw_observed_pairs.tsv",replay)
omitted <- do.call(rbind,lapply(pair_keys,function(pair)
  data.frame(term=raw$term,omit=pair,value=rowMeans(raw[setdiff(pair_keys,pair)]))))
checks[[6]] <- compare_sheet(read62("pool_omissions.tsv"),omitted,"full precision vs handoff for all omissions",
                              c("term","omit"),atol=1e-9,rtol=1e-9,signed="value")
write_checks(do.call(rbind,checks),file.path(products,"62s.tsv"))
