# 87_activity_limits/section_87u13_label_exchanges.R
# Could the fixed adult groups separate the libraries under other genotype labels?
# Unit: one whole library, reassigned within its collection date.
# Inputs: 87t02 counts, 37r1/37s2 reference values and weights, 87u03 linear-program limits.
# Outputs: tables/exchange_libraries.tsv, exchange_reference.tsv, adult_check.tsv and assignments.tsv.
# Working directory: research/R
# Rscript 87_activity_limits/section_87u13_label_exchanges.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_limits/profile_data.R")
nuclear <- "37_nuclear/tables"
x <- load_history("matrix") %>% filter(panel=="lineage")
m <- read.delim(file.path(history_tables,"libraries.tsv")) %>% filter(age=="adult") %>%
     arrange(mark,genotype,sample,.locale="C")
normal <- read.delim(file.path(nuclear,"normal_lineage_scores_10g.tsv.gz"))
weights <- as.data.frame(readRDS(file.path(nuclear,"history_weights.rds"))) %>%
          filter(target=="Zhao",model=="all_measured")
lp <- read.delim(file.path(limit_tables,"history_check_lp.tsv")) %>%
      filter(target=="Zhao",age=="adult")

# 1. Rebuild the two arms by coordinate and source index together.
# Adult measurements play no role in defining these external groups.
key <- c("source_index","chrom","center")
unmatched <- anti_join(weights,x,by=key)
if (nrow(unmatched)) {print(head(unmatched));stop("Absent external site")}
z <- inner_join(x,weights,by=key,relationship="one-to-one") %>%
     inner_join(normal,by=key,relationship="one-to-one") %>% arrange(source_index)
stopifnot(nrow(z)==nrow(weights))
print(c(high=sum(z$w_high>0),low=sum(z$w_low>0)))
reference <- bind_rows(lapply(c("d4","d8","d14","Zhao","Frank"),function(name)
      data.frame(feature=name,high=sum(z$w_high*z[[name]]),low=sum(z$w_low*z[[name]]))))
print(reference)

# 2. Compare the ordinary high/low contrast with the difference
# between the two individual changes, assay by assay.
measure <- bind_rows(lapply(m$sample,function(s)
    data.frame(sample=s,high=sum(z[[s]]*z$w_high),low=sum(z[[s]]*z$w_low))))
libraries <- left_join(m,measure,by="sample",relationship="one-to-one") %>%
    mutate(high_log=log2(high*1e6/total),low_log=log2(low*1e6/total),ratio=log2(high/low))
summary <- libraries %>% group_by(mark) %>%
  summarize(across(c(high_log,low_log,ratio),~mean(.x[genotype=="mut"])-mean(.x[genotype=="ctrl"])),.groups="drop")
print(summary)
stopifnot(max(abs(summary$high_log-summary$low_log-summary$ratio))<1e-12)

# 3. Replace only the control ratios by the independent upper
# limits. Removing each date mean gives a direct check of the
# regression. Four fitted terms leave six residual df here.
ac <- filter(libraries,mark=="ac")
ctrl <- ac$genotype=="ctrl"
adjusted <- ac$ratio
adjusted[ctrl] <- lp$lp_high[match(ac$sample[ctrl],lp$sample)]
stopifnot(max(adjusted[ctrl])<min(adjusted[!ctrl]))
centered <- adjusted-ave(adjusted,ac$date,FUN=mean)
delta <- mean(centered[!ctrl])-mean(centered[ctrl])
residual <- centered-(.5-ctrl)*delta
df <- nrow(ac)-length(unique(ac$date))-1L
se <- sqrt(sum(residual^2)/df*4/nrow(ac))
bound <- data.frame(delta,se,df,lo=delta-qt(.975,df)*se,hi=delta+qt(.975,df)*se,
                   max_control=max(adjusted[ctrl]),min_mutant=min(adjusted[!ctrl]))
print(bound)

# 4. Enumerate every choice of half the samples at each date.
# Use observed ratios here, with no bound substitution. This is
# a label diagnostic conditional on the selected exploratory groups.
dates <- sort(unique(ac$date))
choices <- lapply(dates,function(d) {
  i <- which(ac$date==d)
  stopifnot(sum(ctrl[i])*2==length(i))
  combn(i,length(i)/2,simplify=FALSE)
})
grid <- expand.grid(lapply(choices,seq_along))
observed <- summary$ratio[summary$mark=="ac"]
assignment <- bind_rows(lapply(seq_len(nrow(grid)),function(i) {
  selected <- unlist(Map(function(z,j) z[[j]],choices,as.list(grid[i,])))
  alternate <- seq_len(nrow(ac)) %in% selected
  delta <- mean(ac$ratio[!alternate])-mean(ac$ratio[alternate])
  data.frame(id=i,controls=paste(ac$sample[alternate],collapse="|"),delta,
             as_extreme=abs(delta)>=abs(observed)-1e-12,original=all(alternate==ctrl))
}))
print(filter(assignment,as_extreme))
write_precise(libraries,file.path(limit_tables,"exchange_libraries.tsv"))
write_precise(reference,file.path(limit_tables,"exchange_reference.tsv"))
write_precise(summary,file.path(limit_tables,"adult_contrasts.tsv"))
write_precise(bound,file.path(limit_tables,"adult_check.tsv"))
write_precise(assignment,file.path(limit_tables,"assignments.tsv"))
cat(sum(assignment$as_extreme),"of",nrow(assignment),"absolute changes at least as large. Saved in",limit_tables,"\n")
