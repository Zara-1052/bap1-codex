# Rscript verification/rna/check_65gd05_08.R in mariner_env from research/R.
source("verification/rna/release_checks.R")
checks <- list()
common <- file.path(reference_root,"common_gst")
sets <- release_table("local_inputs.rds")
peaks <- release_table("local_peaks.tsv.gz")
scores <- release_table("local_estimates.tsv")
for (label in names(sets)) {
  alternative <- label=="aug_restricted_to_feb_local"
  folder <- if (alternative) common else local_folder
  ref <- read_source(folder,paste0("local_genes_",label,".tsv.gz"))
  checks[[label]] <- release_check(paste(label,"gene universe"),sets[[label]],ref)
  expected <- read_source(if (alternative) common else old_d,paste0("local_gst_",label,".tsv"))
  current <- scores[scores$table==label,]
  checks[[paste(label,"odds")]] <- release_check(paste(label,"effects"),current,expected,tol=1e-10)
  if (!grepl("restricted",label)) {
    x <- peaks[peaks$table==label,]
    y <- read_source(local_folder,paste0("peak_filter_",label,".tsv.gz"))
    checks[[paste(label,"peak")]] <- release_check(paste(label,"peak masks"),x,y)
  }
}
reference <- rbind(read_source(local_folder,"deletions.tsv"),read_source(common,"deletions.tsv"))
checks$omissions <- release_check("all joint outcome omissions",
           release_table("local_deletions.tsv"),reference,keys=c("table","strata","omitted"),tol=1e-10)
for (file in c("aug_gst_symbols.txt","aug_local_genes.txt")) {
  got <- file.path(if (file=="aug_gst_symbols.txt") run_tables else releases_dir,file)
  stopifnot(identical(readLines(got),readLines(file.path(local_folder,file))))
}
file <- "local_gain_label_crosstab.tsv"
checks$cross <- release_check("label agreement",release_table(file),read_source(old_d,file),
                              c("Feb local gain","Aug local gain"))
pairs <- release_table("overlap_records.rds")
for (variant in c("written","restored")) {
  for (label in names(pairs)) for (rule in c("assigned","overlap")) {
    file <- paste0(variant,"_",rule,"_",label,"_hits.tsv.gz")
    source <- read_source(local_folder,file)
    x <- pairs[[label]][[variant]]
    if (rule=="assigned") x <- subset(x,assigned)
    # The interval fields pass through multiple decimal representations.
    # Canonicalize only after asserting that the coordinates are integral.
    for (field in c("start","end","start_p","end_p")) {
      stopifnot(all(x[[field]]==as.integer(x[[field]])),all(source[[field]]==as.integer(source[[field]])))
      x[[field]] <- as.integer(x[[field]])
      source[[field]] <- as.integer(source[[field]])
    }
    checks[[file]] <- release_check(file,x,source,c("gene","chrom","start_p","end_p"))
  }
  file <- if (variant=="written") "v_g3_local.tsv" else "v_g3_local_restored.tsv"
  checks[[variant]] <- release_check(paste("verifier",variant),release_table(file),
                     read_source(local_folder,paste0(variant,".tsv")),tol=1e-10)
}
file <- "v_g3_local.tsv"
checks$published <- release_check("verifier's original output",release_table(file),
               read_source(file.path(old_runs,"verify/results"),file),tol=1e-10)
gate <- release_table("gate_difference.tsv")
stopifnot(identical(gate$gene,"Slx1b"),!gate$old,gate$restored)
raw <- readLines(file.path(old_runs,"verify/logs/v_g3_gate_diff.log"))
stopifnot(any(grepl("Astra-only genes: ['Slx1b']",raw,fixed=TRUE)))
examples <- release_table("Slx1b_peaks.tsv")
stopifnot(nrow(examples)==1L,examples$start==126695784L,examples$end==126696184L,!examples$gain)
finish_gst(checks,"d05_08")
