# 56_pilot/section_56pi04_paired_response.R
# In the pilot, does the sequence coefficient change in both male pairs?
# Unit: the two observed control-mutant pairs, rotating the P12 selection only.
# Inputs: 56pi03 fitted coefficients and direct signed measurements, 56j raw gaps.
# Outputs: 56_pilot/tables/pilot_{mice,effects,genotypes}.tsv.gz, common_terms.tsv and
# tables/restored/end_* sensitivity tables, historical/unavailable_thresholds.tsv.
# Working directory: research/R
# Rscript 56_pilot/section_56pi04_paired_response.R

suppressPackageStartupMessages(library(dplyr))
source("56_pilot/pilot_contrasts.R")
models <- read.delim(file.path(pilot_folder,"fit_index.tsv"))
reference <- read.delim("56_direction/tables/strand_pilot.tsv.gz")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
historical <- "56_pilot/historical"
dir.create(historical,showWarnings=FALSE)

# 1. Inspect batch 1 first. Compare 3391 against 3139 under both
# age screens. Source pair 2 compares mutant 3201 against 3200.
first <- pilot_read("both_strands","gain")
mice <- pilot_report(first)
print(filter(mice$mice,response=="pilot",metric=="A"))
print(filter(mice$genotypes,response=="pilot",metric=="A"))

# 2. Repeat the paired contrast, preserving all estimable genomic
# intervals. The independent experimental units are the pilot mice.
# Here the interval asks how sensitive the answer is to genomic location.
summarize_study <- function(i) {
  record <- models[i,]
  p <- pilot_read(record$mode,record$group)
  result <- pilot_report(p)
  if (record$group %in% c("P20_high","P20_low")) {
    full <- pilot_read(record$mode,record$group,"restored")
    result$restored <- pilot_report(full)
  }
  result
}
results <- parallel::mclapply(seq_len(nrow(models)),summarize_study,mc.cores=workers)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) {print(models[bad[1],]);stop(results[[bad[1]]])}
observations <- bind_rows(lapply(results,"[[","mice"))
effects <- bind_rows(lapply(results,"[[","effects"))
genotypes <- bind_rows(lapply(results,"[[","genotypes"))
estimates <- list(mice=observations,effects=effects,genotypes=genotypes)
for (name in names(estimates))
  write_precise(estimates[[name]],file.path(pilot_folder,paste0("pilot_",name,".tsv.gz")))
print(effects %>% filter(group=="gain",metric=="A",response=="pilot",result=="mutant_minus_control") %>%
       select(mode,n_ctrl_3139,n_mut_3201,value,lo,hi,pair1,pair2))

# 3. The first historical check assumed both studies used seven
# thresholds. Locate the unmatched rows before comparing the five shared
# definitions for gains and losses, a total of 40 animal-level comparisons.
target <- reference %>% filter(metric=="gap",procedure=="raw",arm %in% c("gain","loss")) %>%
     transmute(sample=animal,comparison=class_name,group=arm,raw=value)
measured <- observations %>% filter(mode=="both_strands",metric=="gap",response=="pilot",
                                 group %in% c("gain","loss")) %>%
     group_by(sample,comparison,group) %>% summarize(full_grid=mean(value),.groups="drop")
key <- c("sample","comparison","group")
absent <- anti_join(target,measured,by=key)
shared <- inner_join(target,measured,by=key,relationship="one-to-one") %>%
      mutate(difference=full_grid-raw)
print(table(absent$comparison))
stopifnot(setequal(absent$comparison,c("both_2","opposed_2")),nrow(shared)==40L,
          max(abs(shared$difference))<1e-7)
write_precise(absent,file.path(historical,"unavailable_thresholds.tsv"))
write_precise(shared,file.path(pilot_folder,"common_terms.tsv"))

# 4. The gene annotation sensitivity changes only the high and low
# P20 groups. Compare all effects and both limits, retaining any group
# that becomes unsupported or newly estimable.
for (name in names(estimates)) {
  previous <- filter(estimates[[name]],group %in% c("P20_high","P20_low"))
  new <- bind_rows(lapply(results,function(r) r$restored[[name]]))
  key <- c("mode","group","comparison","metric","response",
           if (name=="mice") c("screen","sample") else "result")
  joined <- full_join(previous,new,by=key,relationship="one-to-one",suffix=c("_before","_after")) %>%
         mutate(availability_changed=xor(is.na(value_before),is.na(value_after)),
                difference=value_after-value_before,sign_change=sign(value_before)!=sign(value_after))
  if (name!="mice") joined <- joined %>% mutate(interval_change=(lo_before>0)!=(lo_after>0) |
                                                         (hi_before<0)!=(hi_after<0))
  print(data.frame(table=name,rows=nrow(joined),availability=sum(joined$availability_changed),
                 signs=sum(joined$sign_change,na.rm=TRUE),intervals=if (name=="mice") NA_integer_ else sum(joined$interval_change,na.rm=TRUE)))
  write_precise(joined,file.path(pilot_folder,"restored",paste0("end_",name,".tsv.gz")))
}
cat(nrow(observations),"individual values and",nrow(effects),"pooled results in",pilot_folder,"\n")
