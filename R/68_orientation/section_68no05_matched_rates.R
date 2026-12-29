# 68_orientation/section_68no05_matched_rates.R
# Which component of the strand gap changes with developmental direction?
# Unit: a matched preferred-minus-partner difference by arm and chemical channel.
# Inputs: 68no03 summaries and 68no04 independently recovered site means.
# Outputs: tables/strand_rates.tsv, matched_diagnostics.tsv, strand_signs.tsv and figures/orientation_figure.tsv.
# Working directory: research/R
# Rscript 68_orientation/section_68no05_matched_rates.R

suppressPackageStartupMessages(library(dplyr))
source("68_orientation/oriented_rates.R")
folder <- "68_orientation/figures"
dir.create(folder,showWarnings=FALSE)
read_table <- function(file) data.table::fread(file.path(orientation_tables,file),na.strings="NA",data.table=FALSE)
direct <- read_table("balance_direct.tsv")
summary <- read_table("orientation_balance.tsv.gz")
bounds <- read_table("balance_bounds.tsv")
selected <- direct %>% filter(method=="other10",subset %in% c("both","opposed"))
estimates <- summary %>% filter(method=="other10",panel=="reserved")

# 1. Locate every signed difference by the ordered mouse IDs.
# Use the independent site means to reconstruct each side of the
# comparison. Eight rows represent the two mice and four assignments.
rows <- list()
for (pattern in c("both","opposed")) for (arm in c("gain","loss")) {
  d <- selected[selected$subset==pattern & selected$arm==arm,]
  stopifnot(nrow(d)==8L,!anyDuplicated(d[c("sample","split")]))
  for (channel in c("T","M","H")) {
    name <- paste(pattern,channel,sep="_")
    z <- estimates[estimates$arm==arm & estimates$metric==name,]
    x <- z[z$sample=="mice",]
    high <- mean(d[[paste0(channel,"_hi")]])
    low <- mean(d[[paste0(channel,"_lo")]])
    mouse2 <- z$value[z$sample=="CBM2"]
    mouse3 <- z$value[z$sample=="CBM3"]
    direct_gap <- tapply(d[[paste0(channel,"_gap")]],d$sample,mean)
    stopifnot(nrow(z)==3L,abs(high-low-x$value)<1e-8,
          max(abs(direct_gap[mouse_ids]-c(mouse2,mouse3)))<1e-8)
    rows[[length(rows)+1L]] <- data.frame(pattern,arm,channel,minimum_sites=min(d$n),
       maximum_sites=max(d$n),preferred=high,partner=low,difference=x$value,lo=x$lo,hi=x$hi,
       CBM2=mouse2,CBM3=mouse3)
  }
}
figure <- bind_rows(rows)
print(figure)
write_precise(figure,file.path(folder,"orientation_figure.tsv"))
rates <- filter(figure,channel=="T") %>%
  select(pattern,arm,T=difference,lo,hi,CBM2,CBM3) %>%
  inner_join(filter(figure,channel!="T") %>% select(pattern,arm,channel,difference) %>%
       tidyr::pivot_wider(names_from=channel,values_from=difference),by=c("pattern","arm"),
       relationship="one-to-one")
stopifnot(max(abs(rates$T-rates$M-rates$H))<1e-9,max(abs((rates$CBM2+rates$CBM3)/2-rates$T))<1e-9)
print(rates)
write_precise(rates,file.path(orientation_tables,"strand_rates.tsv"))

# 2. Retain the numbers of higher, lower and tied sites separately
# from the weighted arm means. This is the first screen and mouse.
signs <- selected %>% filter(sample=="CBM2",split==11) %>%
  select(subset,arm,base,n,tiles,motifs,target_weight,T_gt_n,T_lt_n,T_eq_n)
print(signs)
write_precise(signs,file.path(orientation_tables,"strand_signs.tsv"))

# 3. How much imbalance remains in the measured and matching mice?
# Stricter depth and failure filters alter the contributing sites too.
diagnostics <- direct %>% group_by(subset,method,arm) %>%
    summarise(across(c(target_weight,avg_T,avg_H,other_T,other_H,T_gap,H_gap,M_gap,fail_gap),mean),
              .groups="drop")
print(filter(diagnostics,subset=="both"))
write_precise(diagnostics,file.path(orientation_tables,"matched_diagnostics.tsv"))
differences <- bounds %>% group_by(subset,method) %>% summarise(across(gap:all_excluded_free_max,mean),.groups="drop")
write_precise(differences,file.path(orientation_tables,"matched_bounds.tsv"))
cat("Saved figure means and diagnostics in",folder,"and",orientation_tables,"\n")
