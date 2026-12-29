# 88_maturation/section_88m15_matched_extension.R
# How much of the original match remains on the common older-age support?
# Unit: a complete row, held assignment, arm and band with inherited genomic weights.
# Inputs: 88m14 direct means, 59 masking match and 88m01 genomic coordinates.
# Outputs: tables/direct_levels.tsv, extended_levels.tsv, extended_sums.tsv.gz,
#          extended_ub.tsv, figure_windows.rds and figure_weights.rds.
# Working directory: research/R
# Rscript 88_maturation/section_88m15_matched_extension.R

suppressPackageStartupMessages(library(dplyr))
source("88_maturation/reference_ranges.R")
profiles <- load_mature("direct_windows")
weights <- load_mature("direct_weights")
panel <- load_mature("panel")
match_table <- as.data.frame(readRDS("59_masking/tables/rematch_ub_6_windows.rds"))
he_names <- read_mature("direct_accessions")$profile

# 1. For each support count only rows observed in all three bands.
# The earlier pool assignments can be reconstructed from the three
# characters following w. Offset by two to select the male pair.
stopifnot(!anyDuplicated(profiles[c("row","band","source")]))
eligible <- profiles %>% group_by(row,source) %>% filter(n()==3) %>% ungroup()
direct <- sums <- list()
for (key in c("c1_depth5","c7_depth5","he")) {
  data <- eligible[eligible$source==key,] %>% as.data.frame()
  supported <- filter(weights,row %in% data$row)
  extra <- switch(key,he=he_names,c7_depth5=mature_cells[2:7],character())
  reference <- c("P7","P21","Granule",extra)
  for (sc in sort(unique(supported$assignment))) {
    e <- as.integer(substr(sc,2,2))
    a <- as.integer(substr(sc,3,3))
    shift <- if (substr(sc,4,4)=="M") 2L else 0L
    columns <- c(paste0("T",c(2-e,6-e,10-a,14-a)+shift),reference)
    for (arm in c("KR","Ac")) for (zone in names(bands)) {
      s <- supported[supported$arm==arm & supported$assignment==sc,]
      p <- data[data$band==zone,]
      selected <- p[match(s$row,p$row),]
      stopifnot(all(selected$row==s$row),nrow(s)>0)
      values <- as.matrix(selected[columns])
      colnames(values) <- c(lab_names,reference)
      average <- as.vector(s$weight%*%values)/sum(s$weight)
      names(average) <- colnames(values)
      meta <- data.frame(assignment=sc,arm,band=zone)
      direct[[length(direct)+1L]] <- data.frame(source=key,meta,n=nrow(s),raw_mass=sum(s$weight),
                                                as.list(average))
      if (key=="he") {
        by_chr <- chromosome_sums(values,s$weight,selected$chrom)
        sums[[length(sums)+1L]] <- data.frame(meta[rep(1,19),],chrom=1:19,by_chr,row.names=NULL)
      }
    }
  }
}
direct_levels <- bind_rows(direct)
extended <- direct_levels %>% filter(source=="he") %>%
        select(assignment,arm,band,n,raw_mass,all_of(c(lab_names,"P7","P21","Granule",he_names)))
print(extended %>% group_by(arm) %>% summarize(least=min(n),most=max(n),retained=min(raw_mass)))
write_precise(direct_levels,file.path(mature_tables,"direct_levels.tsv"))
write_precise(extended,file.path(mature_tables,"extended_levels.tsv"))
numerators <- bind_rows(sums)
write_precise(numerators,file.path(mature_tables,"extended_sums.tsv.gz"))
write_precise(numerators,file.path(mature_tables,"extended_sums_11g.tsv.gz"),digits=11L)

# 2. Save the measurements behind the figure, including every pool
# for each window. Each assignment normalizes within its own arm.
figure_windows <- eligible %>% filter(source=="he") %>%
    select(row,chrom,band,n,all_of(c(dna_columns,"P7","P21","Granule",he_names))) %>%
    mutate(chrom=paste0("chr",chrom)) %>%
    left_join(select(panel,row,chrom,start,end,center,ref),by=c("row","chrom"),relationship="many-to-one")
figure_weights <- weights %>% filter(row %in% figure_windows$row) %>%
    group_by(assignment,arm) %>% mutate(applied=weight/sum(weight)) %>% ungroup()
stopifnot(!anyNA(figure_windows),!anyNA(figure_weights),setequal(figure_windows$row,figure_weights$row))
print(figure_weights %>% distinct(row,arm) %>% count(arm))
saveRDS(as.data.frame(figure_windows),file.path(mature_tables,"figure_windows.rds"))
saveRDS(as.data.frame(figure_weights),file.path(mature_tables,"figure_weights.rds"))

# 3. Check what remained balanced. The 'attained' column is the
# older full-window change. It can differ from the new common-CG
# estimate after requiring older external reference coverage.
keep <- panel %>% filter(row %in% figure_windows$row) %>% select(row,chrom,start)
original <- match_table %>% filter(scenario=="read_only") %>%
  mutate(assignment=paste0("w",early,adult,test_sex)) %>%
  inner_join(keep,by=c("chrom","start"),relationship="many-to-one")
exposures <- original %>% group_by(arm,assignment) %>%
    summarize(n=n(),mass=sum(weight),ess=sum(weight)^2/sum(weight^2),
       ub=weighted.mean(lab_logFC,weight),control_ub=weighted.mean(lab_logc,weight),
       attained=weighted.mean(total_adult,weight),atac=weighted.mean(atac_d,weight),.groups="drop")
print(exposures %>% group_by(arm) %>% summarize(across(c(ub,control_ub,attained,atac),mean)))
write_precise(exposures,file.path(mature_tables,"extended_ub.tsv"))
cat("Saved",nrow(figure_windows),"direct band observations in",mature_tables,"\n")
