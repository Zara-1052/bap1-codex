# From research/R in mariner_env run   Rscript verification/rna/check_17h.R
source("verification/rna/check_table.R")
out <- "16_external_rna/stages"
ref <- "../investigations/perturbation_rna/results/stages"
trial <- "/data2/codex/work/scratch/perturbation_rna/implementation_stage_check/results"
checks <- list()
for (phase in c("implementation_check","fans_provisional","fans_confirmed","TRAP_KD")) {
  source <- if (phase == "implementation_check") trial else file.path(ref,phase)
  current <- if (phase == "TRAP_KD") "fans_confirmed" else phase
  fields <- c("gene_gradients","library_gradients",if (current == "fans_confirmed") "gradient_direct")
  for (suffix in c("","_noclip")) for (type in fields) {
    file <- paste0("raw_fans_",type,suffix,if (type == "gene_gradients") ".tsv.gz" else ".tsv")
    label <- paste(phase,file)
    a <- read_check(file.path(out,current,file))
    b <- read_check(file.path(source,file))
    checks[[label]] <- compare_sheet(a,b,label,atol = 1e-9,rtol = 1e-9,hits = c("pvalue","qvalue"),
        signed = c("effect","ci_low","ci_high"))
    if (type == "gene_gradients") {
      measured <- toupper(a$measured) == "TRUE"
      key <- c("intronic_ratio","intronic_first","intronic_last","intronic_total")
      observed <- a[key]
      prior <- b[key]
      checks[[paste(label,"signs")]] <- compare_sheet(observed,prior,paste(label,"signs"),
                                     atol = 1e-9,rtol = 1e-9,signed = key)
    }
  }
}
write_checks(do.call(rbind,checks),"verification/rna/17h.tsv")
