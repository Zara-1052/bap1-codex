# 97_conference/section_97cf04_rna_and_accessibility.R
# Are methylation increases more common among genes losing RNA or ATAC?
# Unit: one minimum-q symbol and its adult expression or differential peaks.
# Inputs: 97cf01 and 02, adult 11a workbook and 66t0 symbol releases.
# Outputs: tables/rna_symbols.tsv.gz, scatter.tsv.gz, expression_trend.tsv,
# atac_symbols.tsv.gz, heatmap_cells.tsv and heatmap_tests.tsv.
# Working directory: research/R
# Rscript 97_conference/section_97cf04_rna_and_accessibility.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("97_conference/peak_symbols.R")
out <- "97_conference/tables"
dna <- data.table::fread(file.path(out,"paired.tsv.gz"),data.table=FALSE,na.strings="NA")
rna <- read.delim("11_workbooks/tables/adult_genes.tsv") %>%
    select(gene=gene_symbol, log2FC=log2FoldChange, padj, baseMean)
alpha <- .05
cutoff <- .30

# 1. A joint chemical change was defined from the signs of two tests.
# The historical scatter then excluded symbols without an RNA estimate.
# Preserve those exclusions, including unmapped symbols, before fitting.
joint <- filter(dna,both) %>% left_join(rna,by="gene",relationship="one-to-one") %>%
    mutate(in_plot=quadrant=="Q4" & is.finite(log2FC), combined_pct=100*combined,
       status=case_when(!is.finite(log2FC)~"unmeasured",padj<alpha & log2FC>cutoff~"RNA up",
           padj<alpha & log2FC< -cutoff~"RNA down",padj<alpha~"small effect",TRUE~"below"))
print(count(joint,quadrant,in_plot))
print(filter(joint,gene=="Syt1") %>% select(gene,points_M,points_H,combined_pct,log2FC,padj))
print(head(filter(joint,quadrant=="Q4",!in_plot) %>% select(gene,quadrant,combined_pct,log2FC)))
write_precise(joint,file.path(out,"rna_symbols.tsv.gz"))
scatter <- filter(joint,in_plot) %>% arrange(desc(combined))
test <- cor.test(scatter$combined_pct,scatter$log2FC,method="spearman",exact=FALSE)
fit <- lm(log2FC~combined_pct,data=scatter)
axis <- data.frame(combined_pct=seq(min(scatter$combined_pct),max(scatter$combined_pct),length.out=80))
trend <- cbind(axis,predict(fit,axis,interval="confidence"))
summary <- data.frame(n=nrow(scatter),rho=unname(test$estimate),p=test$p.value,
                      slope=unname(coef(fit)[2]),intercept=unname(coef(fit)[1]))
print(summary)
write_precise(scatter,file.path(out,"scatter.tsv.gz"))
write_precise(trend,file.path(out,"expression_trend.tsv"))
write_precise(summary,file.path(out,"scatter_summary.tsv"))

# 2. The RNA direction heatmap uses all genes significant for both RNA
# and 5mCG. No 5hmCG or RNA fold threshold enters the eligibility rule.
M <- filter(dna,pass_M) %>% select(gene,chr_M,start_M,end_M,difference_M,q_M)
measured <- left_join(M,rna,by="gene",relationship="one-to-one")
calls <- filter(measured,padj<alpha)
write_precise(measured,file.path(out,"rna_all_methylated.tsv.gz"))

# 3. Pool ATAC calls by symbol. A gain and a loss may cancel. Net zero
# also includes genes without any assigned peak. Keep these cases distinct.
annotated <- lapply(c("up","down","up_bed","down_bed"),peak_symbols)
names(annotated) <- c("up","down","up_bed","down_bed")
count_peaks <- function(x,release) {
    symbols <- x[[release]]
    names <- sort(unique(symbols[!is.na(symbols) & symbols!=""]),method="radix")
    data.frame(gene=names,n=tabulate(match(symbols,names),nbins=length(names)))
}
net_accessibility <- function(release, suffix) {
    up <- count_peaks(annotated[[paste0("up",suffix)]],release)
    down <- count_peaks(annotated[[paste0("down",suffix)]],release)
    M %>% left_join(rename(up,n_atac_up=n),by="gene",relationship="one-to-one") %>%
        left_join(rename(down,n_atac_down=n),by="gene",relationship="one-to-one") %>%
        mutate(release,geometry=if_else(suffix=="","as_printed","BED"),
            n_atac_up=coalesce(n_atac_up,0L),n_atac_down=coalesce(n_atac_down,0L),
            net_atac=n_atac_up-n_atac_down,eligibility=case_when(
                n_atac_up+n_atac_down==0~"no assigned peaks", net_atac==0~"equal counts",TRUE~"nonzero"))
}
main <- net_accessibility("v321","")
print(count(main,eligibility))
all_atac <- bind_rows(main,net_accessibility("v320",""),net_accessibility("v322",""),
                      net_accessibility("v321","_bed"))
write_precise(all_atac,file.path(out,"atac_symbols.tsv.gz"))

# 4. Each cell shows observed divided by expected under independence.
# The historical cell label called this an odds ratio. Fisher's odds
# ratio uses the whole table. Keep both numerical quantities visible.
direction_table <- function(m,other,label) {
    tab <- table(M=ifelse(m>0,"up","down"),other=ifelse(other>0,"up","down"))
    null <- outer(rowSums(tab),colSums(tab))/sum(tab)
    original <- fisher.test(tab)
    cells <- data.frame(analysis=label,as.data.frame(tab,responseName="observed"),
        expected=as.vector(null),observed_over_expected=as.vector(tab/null)) %>%
        mutate(printed_expected=sprintf("%.0f",round(expected,1)),
               historical_label=sprintf("OR %.2f",observed_over_expected),
               corrected_label=sprintf("O/E %.2f",observed_over_expected))
    stats <- data.frame(analysis=label,n=sum(tab),odds=unname(original$estimate),
         lower=original$conf.int[1],upper=original$conf.int[2],p=original$p.value)
    list(cells=cells,stats=stats)
}
results <- list(RNA=direction_table(calls$difference_M,calls$log2FC,"RNA"))
for (d in split(all_atac,list(all_atac$release,all_atac$geometry),drop=TRUE)) {
    input <- filter(d,net_atac!=0)
    label <- paste("ATAC",d$release[1],d$geometry[1])
    results[[label]] <- direction_table(input$difference_M,input$net_atac,label)
}
cells <- bind_rows(lapply(results,"[[","cells"))
tests <- bind_rows(lapply(results,"[[","stats"))
print(tests)
print(filter(cells,analysis %in% c("RNA","ATAC v321 as_printed")))
write_precise(cells,file.path(out,"heatmap_cells.tsv"))
write_precise(tests,file.path(out,"heatmap_tests.tsv"))
cat("Saved adult RNA and accessibility comparisons in",out,"\n")
