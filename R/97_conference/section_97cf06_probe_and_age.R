# 97_conference/section_97cf06_probe_and_age.R
# Do adult GST gains coincide with 5mCG gains? Are the same genes linked
# to an age gain of GST only in mutants? These panels use different units.
# Inputs: February GST tests, 65gg01 links, 65p02 assigned symbols,
# 66t3 genes with classifiable DNA and 97cf01–02.
# Outputs: tables/volcano_gst.tsv.gz, overlap_bars.tsv, overlap_tests.tsv,
# age_counts.tsv, age_genes.tsv.gz, age_enrichment.tsv and age_names.tsv.
# Working directory: research/R
# Rscript 97_conference/section_97cf06_probe_and_age.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("97_conference/peak_symbols.R")
out <- "97_conference/tables"
adult_path <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),
                        "mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt")
hits_file <- "65_gst_genes/tables/legacy_q_dedup_inclusive.tsv.gz"
assigned_file <- "65_methylation_panels/tables/mecp2_gene_level_all_assigned.tsv.gz"
measured <- readRDS("66_noncg/tables/legacy86/gene_marks.rds")$genes
threshold <- .05
highlights <- c("Syt1","Zbtb20","Trpm3","Epha3","Mcu","Cntnap2","Lpp","Dlgap1","Arhgap26","Cdh8")
read_sheet <- function(file) data.table::fread(file,sep="\t",data.table=FALSE,na.strings=c("","NA"))
data.table::setDTthreads(2L)

# 1. The adult panel assigns direction to each tested interval at the
# source FDR. Preserve the twelve largest named effects and the minimum
# FDR per highlighted symbol in that order before deduplicating labels.
adult <- data.table::fread(adult_path,sep="\t",quote="",data.table=FALSE,
       select=c("seqnames","start","end","SYMBOL","Fold","FDR"),na.strings=c("","NA")) %>%
    mutate(input=row_number(),height=-log10(pmax(FDR,1e-300)),
           direction=case_when(FDR<threshold & Fold>0~"gain", FDR<threshold & Fold<0~"loss",TRUE~"below"))
named <- filter(adult,direction!="below",!is.na(SYMBOL),SYMBOL!="")
top <- named %>% arrange(desc(abs(Fold))) %>% distinct(SYMBOL,.keep_all=TRUE) %>% slice_head(n=12)
key <- named %>% filter(SYMBOL %in% highlights) %>% arrange(FDR) %>% distinct(SYMBOL,.keep_all=TRUE)
labels <- bind_rows(top,key) %>% distinct(SYMBOL,.keep_all=TRUE)
adult$display <- adult$input %in% labels$input
print(count(adult,direction))
print(labels[c("SYMBOL","Fold","FDR")])
write_precise(adult,file.path(out,"volcano_gst.tsv.gz"))

# 2. Preserve the two original directional overlaps and show that a gene
# can enter both columns. The four printed percentages use all called genes
# as denominators. Their odds ratio instead used only overlap events.
genes <- read_sheet(hits_file) %>% filter(direction %in% c("hyper","hypo")) %>%
    mutate(up=up_count>0L,down=down_count>0L)
print(count(genes,direction,up,down))
bars <- genes %>% tidyr::pivot_longer(c(up,down),names_to="probe",values_to="overlap") %>%
    group_by(direction,probe) %>%
    summarise(n=n(),hits=sum(overlap),percent=100*hits/n,.groups="drop")
write_precise(bars,file.path(out,"overlap_bars.tsv"))
enrichment <- function(name,positive,comparison) {
    tab <- matrix(c(sum(genes$direction=="hyper" & positive),sum(genes$direction=="hyper" & comparison),
                    sum(genes$direction=="hypo" & positive),sum(genes$direction=="hypo" & comparison)),
                  nrow=2,byrow=TRUE)
    fit <- fisher.test(tab)
    data.frame(name,events=sum(tab),both=sum(positive & comparison),neither=sum(!positive & !comparison),
               odds=unname(fit$estimate),lo=fit$conf.int[1],hi=fit$conf.int[2],p=fit$p.value)
}
overlap <- with(genes,bind_rows(enrichment("historical",up,down),
                                 enrichment("any gain",up,!up),
                                 enrichment("any loss",down,!down)))
print(overlap)
write_precise(overlap,file.path(out,"overlap_tests.tsv"))

# 3. Young relative to adult was negated in 97cf02. These counts are
# separate tests in each genotype, not a test of interaction.
control <- read_sheet(file.path(out,"age_control.tsv.gz"))
mutant <- read_sheet(file.path(out,"age_mutant.tsv.gz"))
counts <- bind_rows(Control=control,Mutant=mutant,.id="genotype") %>% count(genotype,direction)
increase <- filter(counts,direction=="gain")
print(counts)
cat("Mutant to control ratio of age gains",increase$n[2]/increase$n[1],"\n")
write_precise(counts,file.path(out,"age_counts.tsv"))

# 4. Keep the historical restriction on DNA changes. It required an
# adult assigned GST test, even though the denominator did not. Compare
# removing that condition and requiring it in both numerator and reference.
ctrl_links <- peak_symbols("age_control")
mut_links <- peak_symbols("age_mutant")
assigned <- read_sheet(assigned_file)
paired <- read_sheet(file.path(out,"paired.tsv.gz"))
population <- paired %>% transmute(gene,typed=gene %in% measured$gene,
                                   assigned=gene %in% assigned$gene,opposed=quadrant=="Q4")
assemble <- function(version) {
    x <- population %>% mutate(version=.env$version,ctrl_age=gene %in% ctrl_links[[.env$version]],
                                     mut_age=gene %in% mut_links[[.env$version]],
                                     unique_age=mut_age & !ctrl_age)
    x
}
all_genes <- bind_rows(lapply(c("v321","v320","v322"),assemble))
write_precise(all_genes,file.path(out,"age_genes.tsv.gz"))
report <- function(d,definition) {
    if (definition=="both assigned") d <- filter(d,assigned)
    gain <- d$unique_age
    hit <- if (definition=="historical") d$assigned & d$opposed else d$opposed
    table <- matrix(c(sum(gain & hit),sum(gain & !hit),sum(!gain & hit),sum(!gain & !hit)),2,byrow=TRUE)
    result <- fisher.test(table)
    data.frame(version=d$version[1],definition,universe_n=nrow(d),mut_unique_aging_n=sum(gain),
               coordinated_n=sum(hit),overlap_observed=sum(gain & hit),
               overlap_expected=sum(gain)*sum(hit)/nrow(d),odds_ratio=unname(result$estimate),
               ci_lower=result$conf.int[1],ci_upper=result$conf.int[2],p_value=result$p.value)
}
summaries <- bind_rows(lapply(split(filter(all_genes,typed),all_genes$version[all_genes$typed]),function(d) {
    bind_rows(report(d,"historical"),report(d,"all DNA"),report(d,"both assigned"))
}))
print(summaries)
write_precise(summaries,file.path(out,"age_enrichment.tsv"))
names_used <- all_genes %>% group_by(gene) %>% filter(n_distinct(unique_age)>1L) %>% ungroup()
print(head(names_used))
write_precise(names_used,file.path(out,"age_names.tsv"))
cat("Saved adult directional overlaps and the separate age comparison in",out,"\n")
