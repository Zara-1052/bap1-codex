# 59_cerebellar_dnmt/section_59dn20_report_tables.R
# Which measurements and denominators underlie the five published analysis tables?
# Unit: one reported trajectory, sparse library or read-filter rule.
# Inputs: 59dn01, 03–04 and 19. Raw filter intervals use archived estimates
# unless all four per-call files are present.
# Outputs: 59_cerebellar_dnmt/report/*.tsv with each quantity before display rounding.
# Working directory: research/R
# Rscript 59_cerebellar_dnmt/section_59dn20_report_tables.R

suppressPackageStartupMessages(library(dplyr))
source("59_cerebellar_dnmt/filter_effects.R")
report <- "59_cerebellar_dnmt/report"
dir.create(report,showWarnings=FALSE)
sequence_order <- c("all","stable","loss","gain","gain_KR","gain_Aclow","gain_neither_noac","loss_Aclow")
effects <- read.delim(file.path(dnmt_tables,"effects.tsv.gz"))
observations <- read.delim(file.path(dnmt_tables,"support.tsv.gz"))
sizes <- read.delim(file.path(dnmt_tables,"eligible.tsv"))
rules <- read.delim(file.path(dnmt_raw,"retained_by_rule.tsv"))
bounds <- read.delim(file.path(dnmt_raw,"bounds_by_screen.tsv"))
overlap <- read.delim(file.path(dnmt_raw,"release_overlap.tsv"))
scope <- read.delim(file.path(dnmt_raw,"comparison_scope.tsv"))
computed <- all(scope$combined_from_calls)
location <- if (computed) file.path(dnmt_raw,"independent") else file.path(study_archive,"results")
filtered <- read.delim(file.path(location,"raw_effects.tsv.gz"))
derived <- read.delim(file.path(dnmt_raw,"derived_contrasts.tsv"))
samples <- dnmt_names[1:4]
wide <- function(table,id,field) {
  table %>% filter(sample %in% samples) %>% select(all_of(c(id,"sample",field))) %>%
       tidyr::pivot_wider(names_from="sample",values_from=all_of(field)) %>% select(all_of(c(id,samples)))
}

# 1. Library means and their equal-weight contrast. The counts in
# the second table apply only to screen 11, not the average in the first.
levels <- filter(effects,mode=="observed",metric=="T",group %in% sequence_order)
difference <- levels %>% filter(sample=="difference") %>% select(group,value,lo,hi)
amount <- wide(levels,"group","value") %>% inner_join(difference,by="group",relationship="one-to-one") %>%
    arrange(match(group,sequence_order))
first <- filter(observations,mode=="observed",screen==11)
coverage <- filter(sizes,screen==11) %>% select(group,windows,exact) %>%
    inner_join(wide(first,"group","dyads"),by="group",relationship="one-to-one") %>%
    arrange(match(group,sequence_order))
stopifnot(identical(amount$group,sequence_order),identical(coverage$group,sequence_order))
print(amount)
write_precise(amount,file.path(report,"total_by_group.tsv"))
write_precise(coverage,file.path(report,"screen11_support.tsv"))

# 2. The range is over coverage across screens. The coefficient
# interval instead uses chromosome omissions. Only the genotype
# difference carries a displayed interval for the centered slope.
paired <- filter(effects,group=="gain",mode=="paired",metric=="A") %>%
   select(sample,paired=value,lo,hi)
centered <- filter(effects,group=="gain",mode=="He",metric=="A_centered") %>%
   select(sample,centered=value,centered_lo=lo,centered_hi=hi)
ranges <- filter(observations,group=="gain",mode=="paired") %>% group_by(sample) %>%
   summarise(minimum=min(dyads),maximum=max(dyads),.groups="drop")
display <- c(samples,"difference",dnmt_names[5])
direction <- data.frame(sample=display) %>% left_join(ranges,by="sample",relationship="one-to-one") %>%
   left_join(paired,by="sample",relationship="one-to-one") %>%
   left_join(centered,by="sample",relationship="one-to-one")
print(direction)
write_precise(direction,file.path(report,"direction.tsv"))

# 3. The first deletion library lies just below 0.845. Rounding to
# three places before displaying two decimals can change the last
# digit. The earlier display routine is unavailable. Test the
# two plausible formatting conventions separately. Decimal half up
# uses integer thousandths to avoid a binary tie at 0.845.
value <- direction$centered[direction$sample=="deletion1"]
thousandths <- floor(1000*value+.5)
half_up <- floor((thousandths+5)/10)/100
rounding <- data.frame(sample="deletion1",value,three_decimals=sprintf("%.3f",value),
                via_R=sprintf("%+.2f",as.numeric(sprintf("%.3f",value))),
                via_decimal_half_up=sprintf("%+.2f",half_up),
                direct=sprintf("%+.2f",value),display_error=half_up-value)
print(rounding)
write_precise(rounding,file.path(report,"rounding.tsv"))

# 4. The archive retains uncertainty estimates for the optional
# mapping diagnostic even where the read files have been released.
# Recalculate the point differences from the component libraries and
# label the origin of the uncertainty explicitly.
t <- filter(filtered,mode=="observed",group=="gain",metric=="T",filter %in% names(cutoffs))
genotype_interval <- function(method,feature) {
  x <- derived %>% filter(filter %in% names(cutoffs),mode==method,metric==feature,group=="gain",
                         sample=="difference") %>% select(filter,value)
  y <- filtered %>% filter(filter %in% names(cutoffs),mode==method,metric==feature,group=="gain",
                          sample=="difference") %>% select(filter,lo,hi)
  inner_join(x,y,by="filter",relationship="one-to-one")
}
raw_table <- wide(t,"filter","value") %>%
   inner_join(genotype_interval("observed","T"),by="filter",relationship="one-to-one") %>%
   inner_join(genotype_interval("He","A_net"),by="filter",relationship="one-to-one",suffix=c("_T","_A")) %>%
   arrange(match(filter,names(cutoffs))) %>% mutate(intervals=if (computed) "per-call" else "archived")
print(raw_table)
write_precise(raw_table,file.path(report,"read_filter.tsv"))
tested <- derived %>% filter(mode=="observed",group=="gain",sample=="difference",metric=="T",
         endsWith(filter,"_minus_none")) %>% transmute(filter=sub("_minus_none$","",filter),change=value)
limits <- bounds %>% filter(group=="gain") %>% group_by(filter) %>%
     summarise(max_bound=max(conservative_shift),mean_bound=mean(conservative_shift),.groups="drop") %>%
     left_join(tested,by="filter",relationship="one-to-one")
stopifnot(all(abs(limits$change[limits$filter!="none"])<=limits$mean_bound[limits$filter!="none"]))
write_precise(limits,file.path(report,"filter_limits.tsv"))

# 5. Counts through deduplication are paired fragments. Agreement
# uses a different denominator, strands observed once in both sources.
library <- rules %>% filter(filter=="none") %>% select(sample,pairs,distinct) %>%
    inner_join(rules %>% filter(filter=="run3") %>% select(sample,fragments),by="sample",relationship="one-to-one") %>%
    inner_join(filter(overlap,filter=="none"),by="sample",relationship="one-to-one") %>%
    transmute(sample,pairs,distinct,run3=distinct-fragments,shared,raw,agree,unit_both) %>%
    arrange(match(sample,samples))
print(library)
write_precise(library,file.path(report,"read_overlap.tsv"))
cat("Saved five tables and their sensitivity checks in",report,"\n")
