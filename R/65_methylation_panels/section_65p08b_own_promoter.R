# 65_methylation_panels/section_65p08b_own_promoter.R
# Does an active gene body have an active promoter at its own locus?
# Unit    One selected 5mC gene interval, linked to at most one promoter.
# Inputs  65p04 interval calls and 65m01 ordered gene and promoter annotations.
# Outputs 65_methylation_panels/tables/ promoter_links.tsv.gz,
#         promoter_link_changes.tsv and state_crosswalk_{symbol,locus,bed}.tsv.
# From research/R run   Rscript 65_methylation_panels/section_65p08b_own_promoter.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_panels/panel_inputs.R")
source("65_methylation_panels/state_tables.R")
calls <- read_panel_file("dmr_states.rds")
annotation_rows <- readRDS(file.path(tables,"annotated.rds"))
genes <- calls$gene_mc
prom <- calls$prom_mc
body <- genes %>% select(gene,chr,start,end,chromatin_state)
tested <- prom %>% transmute(gene,p_chr=chr,p_start=start,p_end=end,
                         promoter_state=chromatin_state,promoter_bed=state_bed)

# 1. The historical join took the first symbol at a promoter interval,
# then the first remaining promoter for each symbol. Retain both losses.
by_coord <- distinct(tested,p_chr,p_start,p_end,.keep_all=TRUE)
by_name <- distinct(by_coord,gene,.keep_all=TRUE)
cat(nrow(tested)-nrow(by_coord),"duplicate positions and",
    nrow(by_coord)-nrow(by_name),"further repeated symbols\n")
historical <- left_join(body,by_name,by="gene",relationship="one-to-one")
print(head(filter(historical,is.na(promoter_state))))

# 2. Pair each gene with the promoter at the same genomic boundary.
# The three annotation files are in matched order. Verify name, chromosome,
# shared boundary and TSS center before using that order to disambiguate.
a <- annotation_rows$genes
b <- annotation_rows$promoters
s <- annotation_rows$tss
anchor <- (s$Start+s$End)/2
stopifnot(identical(a$Name,b$Name),identical(a$Name,s$Name),
          identical(a$Chromosome,b$Chromosome),identical(a$Chromosome,s$Chromosome),
          all((a$Start==b$End & a$Start==anchor) | (a$End==b$Start & a$End==anchor)))
matching <- data.frame(gene=a$Name,chr=paste0("chr",a$Chromosome),start=a$Start,end=a$End,
      p_chr=paste0("chr",b$Chromosome),p_start=b$Start,p_end=b$End)
located <- left_join(body,matching,by=c("gene","chr","start","end"),relationship="one-to-one")
stopifnot(!anyNA(located$p_chr))
distinct_tests <- distinct(tested)
own <- left_join(located,distinct_tests,by=c("gene","p_chr","p_start","p_end"),relationship="many-to-one")
stopifnot(nrow(own)==nrow(body),identical(own$gene,historical$gene))
links <- own %>% mutate(old_chr=historical$p_chr,old_start=historical$p_start,old_end=historical$p_end,
   old_state=historical$promoter_state,old_bed=historical$promoter_bed,
   mismatch=!is.na(old_chr) & (p_chr!=old_chr | p_start!=old_start | p_end!=old_end),
   missing_old=is.na(old_state),missing_own=is.na(promoter_state),
   state_change=coalesce(old_state,"missing")!=coalesce(promoter_state,"missing"))
changes <- filter(links,mismatch | state_change)
print(changes %>% select(gene,old_state,promoter_state,mismatch,state_change))
write_precise(links,file.path(panel_dir,"promoter_links.tsv.gz"))
write_precise(changes,file.path(panel_dir,"promoter_link_changes.tsv"))

# 3. Separate changing the assignment rule from moving a BED boundary.
# Include unmeasured promoters in every denominator.
crosswalk <- function(promoter) {
  label <- coalesce(promoter,"no promoter record")
  counts <- table(factor(body$chromatin_state,levels=state_order),label)
  data.frame(gene_body_state=rownames(counts),as.data.frame.matrix(counts),
             check.names=FALSE,row.names=NULL)
}
comparisons <- list(symbol=crosswalk(links$old_state),locus=crosswalk(links$promoter_state),
                    bed=crosswalk(links$promoter_bed))
for (version in names(comparisons)) {
  print(comparisons[[version]][1:2,])
  write_precise(comparisons[[version]],file.path(panel_dir,paste0("state_crosswalk_",version,".tsv")))
}
cat("Saved",nrow(links),"links and",nrow(changes),"exceptions in",panel_dir,"\n")
