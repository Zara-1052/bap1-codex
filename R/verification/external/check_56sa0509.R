# Rscript verification/external/check_56sa0509.R
# Every signed slope and interval, and all released omissions. The
# direct site and null checks are performed independently in 56sa07.
source("verification/external/strand_audit.R")
effect_key <- c("pair","group","measurement","model","score")
checks <- list(
  audit_table("effects",effect_key),
  audit_table("delete_chromosome",effect_key),
  audit_table("contrasts",c("contrast","measurement","model","score")),
  audit_table("correlations",c("panel","score")),
  audit_table("coverage",c("pair","group","model","term","outcome")),
  audit_table("support",c("pair","group","sample")),
  audit_table("signs",c("pair","group","enzyme","orientation")))
# Count fields on the unmatched half-weight panels must be exact.
for (name in c("support","signs")) {
  a <- read_tsv(file.path(strand_tables,paste0(name,".tsv")))
  b <- read_tsv(file.path(audit_reference,paste0(name,".tsv")))
  keys <- if (name=="support") c("pair","group","sample") else c("pair","group","enzyme","orientation")
  fields <- c(keys,if (name=="support") c("support","both","one_each","shared_plus","shared_minus") else
                     c("c_mass","m_mass"))
  checks[[paste0(name,"_half")]] <- compare_tables(a[a$group!="matched",fields],b[b$group!="matched",fields],
            paste0(name,"_half"),keys)
}
values <- read_tsv(file.path(strand_tables,"individual_checks.tsv"))
null <- read_tsv(file.path(strand_tables,"uniform_shifts.tsv"))
stopifnot(nrow(values)==12,nrow(null)==12,max(abs(values$direct-values$grouped))<1e-10,max(abs(null$error))<1e-8)
save_comparison(dplyr::bind_rows(checks),"verification/external/56sa0509.tsv")
