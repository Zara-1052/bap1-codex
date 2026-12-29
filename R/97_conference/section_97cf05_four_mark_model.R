# 97_conference/section_97cf05_four_mark_model.R
# Which genes determine the odds ratios in the four-mark forest plot?
# Unit: a gene with a usable signal for all four marks, after the legacy
# feature-table eligibility test. Outcome: significant increase in 5mCG.
# Inputs: 06e adult calls, 11a RNA, 97cf02 gene assignments, control
# ubiquitin signal and the first two control columns of the hmCG extract.
# Outputs: tables/model_{input,excluded,eligibility,peaks,changes}.tsv.gz,
# coefficients.tsv, models.rds and model_inputs.tsv.
# Working directory: research/R
# Rscript 97_conference/section_97cf05_four_mark_model.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("97_conference/peak_symbols.R")
out <- "97_conference/tables"
root <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c/biomodal/downstream")
inputs <- c(signal=file.path(root,"data/k119ub_gene_signal.tsv"),
            extract=file.path(root,"modality/outputs/run-5/outputs_CG/Results",
                  "gencode.vM25.mouse.genes.annotation/Extract_20260402_190326",
                  "Extract_hmc_regional-frac_20260402_190326.tsv.gz"))
write_precise(data.frame(file=inputs,sha256=vapply(inputs,function(f) digest::digest(file=f,algo="sha256"),"")),
              file.path(out,"model_inputs.tsv"))
dna <- readRDS("06_reported_regions/historical/annotations/gene_calls.rds")$adult_mc
rna <- read.delim("11_workbooks/tables/adult_genes.tsv")
atlas <- read.delim(inputs["signal"])
extract <- read.delim(inputs["extract"],check.names=FALSE)
peaks <- c("atac","k27ac","k27me3","k119ub")
data.table::setDTthreads(1L)

# 1. The earlier lab model used several features that are absent from
# the plotted regression. Their availability nevertheless determines
# who enters. Compare the missing measurements before any filtering.
print(names(extract)[4:11])
stopifnot(all(grepl("-ctrl-",names(extract)[c(4,6)])))
baselines <- data.frame(gene=extract$Name,baseline_hmc=(extract[[4]]+extract[[6]])/2) %>%
    distinct(gene,.keep_all=TRUE)
signal <- atlas %>% filter(is.finite(gb_ctrl_signal)) %>%
    transmute(gene=symbol,k119ub=gb_ctrl_signal) %>% distinct(gene,.keep_all=TRUE)
measured <- rna %>% filter(is.finite(baseMean)) %>%
    transmute(gene=gene_symbol,log_expression=log10(baseMean+1))
population <- dna %>% transmute(gene,chr,start,end,baseline_mc=mean_mod_group1,
      cpg_density=num_contexts/(end-start), log_gene_length=log10(end-start),
      hyper_dmr=significant & mod_difference>0,mod_difference,dmr_qvalue,significant) %>%
    left_join(signal,by="gene",relationship="one-to-one") %>%
    left_join(baselines,by="gene",relationship="one-to-one") %>%
    left_join(measured,by="gene",relationship="one-to-one") %>%
    mutate(available=is.finite(k119ub) & is.finite(baseline_hmc) & is.finite(log_expression))
print(count(population,available))
print(head(filter(population,!available)))
controls <- peak_symbols("control")
bed_controls <- peak_symbols("control_bed")
control_counts <- function(annotations,version) {
    annotations %>% transmute(gene=.data[[version]]) %>% filter(!is.na(gene),gene!="") %>%
        count(gene,name="atac_count")
}
eligibility <- population %>% left_join(control_counts(controls,"v321"),by="gene",relationship="one-to-one") %>%
    mutate(in_legacy=available & !is.na(atac_count))
print(count(eligibility,in_legacy,hyper_dmr))
write_precise(eligibility,file.path(out,"model_eligibility.tsv.gz"))

# 2. The nearest tested summit supplies its Fold. An exact tie is resolved
# by annotation order, before selecting the coefficient or its significance.
closest <- function(x,mark,version) {
    x %>% transmute(gene=.data[[version]],mark,source_row,returned,distance,Fold,FDR) %>%
        filter(!is.na(gene),gene!="") %>% arrange(returned) %>% group_by(gene) %>%
        mutate(peaks=n(),ties=sum(abs(distance)==min(abs(distance)))) %>%
        slice_min(abs(distance),n=1L,with_ties=FALSE) %>% ungroup()
}
assigned <- setNames(lapply(peaks,peak_symbols),peaks)
first <- closest(assigned$k119ub,"k119ub","v321")
print(head(filter(first,ties>1L)))
nearest_by_mark <- function(version) {
    bind_rows(lapply(peaks,function(k) closest(assigned[[k]],k,version)))
}
main_peaks <- nearest_by_mark("v321")
write_precise(main_peaks,file.path(out,"model_peaks.tsv.gz"))
assemble <- function(peak_rows,control_rows,version) {
    features <- peak_rows %>% select(gene,mark,Fold) %>%
        tidyr::pivot_wider(names_from=mark,values_from=Fold,names_glue="{mark}_fold")
    population %>%
        left_join(control_counts(control_rows,version),by="gene",relationship="one-to-one") %>%
        left_join(features,by="gene",relationship="one-to-one") %>%
        mutate(in_legacy=available & !is.na(atac_count),
               included=in_legacy & is.finite(atac_fold+k27ac_fold+k27me3_fold+k119ub_fold))
}
all_genes <- assemble(main_peaks,controls,"v321")
included <- filter(all_genes,included)
excluded <- filter(all_genes,!included)
print(count(all_genes,in_legacy,included))
print(filter(all_genes,gene=="Syt1"))
write_precise(included,file.path(out,"model_input.tsv.gz"))
write_precise(excluded,file.path(out,"model_excluded.tsv.gz"))

# 3. Hold the other changes fixed. A one-unit change in log2 Fold
# multiplies the fitted odds by exp(beta). These are associations among
# the selected genes. They do not measure recruitment or mediation.
fit_four <- function(x) {
    d <- filter(x,included)
    glm(hyper_dmr ~ atac_fold+k27ac_fold+k27me3_fold+k119ub_fold,
        data=d,family=binomial())
}
main_fit <- fit_four(all_genes)
print(summary(main_fit)$coefficients)
describe <- function(fit,version) {
    b <- coef(fit)
    interval <- confint.default(fit)
    data.frame(version,term=names(b),n=nobs(fit),estimate=b,or=exp(b),
               or_lower=exp(interval[,1]),or_upper=exp(interval[,2]),
               p_value=summary(fit)$coefficients[,4],row.names=NULL)
}
# 4. Test the start convention of the consensus control BED separately
# from changing the Entrez-to-symbol version. Do not change summit widths.
variants <- list(as_printed=all_genes,control_BED=assemble(main_peaks,bed_controls,"v321"),
                 v320=assemble(nearest_by_mark("v320"),controls,"v320"),
                 v322=assemble(nearest_by_mark("v322"),controls,"v322"))
changes <- bind_rows(lapply(names(variants),function(k) {
    x <- variants[[k]]
    stopifnot(identical(x$gene,all_genes$gene))
    different <- function(a,b) xor(is.na(a),is.na(b)) | (!is.na(a) & !is.na(b) & a!=b)
    delta <- vapply(paste0(peaks,"_fold"),function(p) different(x[[p]],all_genes[[p]]),
                    logical(nrow(x)))
    data.frame(version=k,gene=x$gene,original=all_genes$included,current=x$included,
               changed_count=different(x$atac_count,all_genes$atac_count),changed_fold=rowSums(delta)>0)
})) %>% filter(original!=current | changed_count | changed_fold)
print(count(changes,version,original,current))
write_precise(changes,file.path(out,"model_changes.tsv.gz"))
fits <- lapply(variants,fit_four)
coefs <- bind_rows(lapply(names(fits),function(k) describe(fits[[k]],k)))
print(filter(coefs,term=="k119ub_fold"))
saveRDS(fits,file.path(out,"models.rds"))
write_precise(coefs,file.path(out,"coefficients.tsv"))
cat("Saved eligibility, peak choices and model comparisons in",out,"\n")
