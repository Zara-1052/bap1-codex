source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("verification/chromatin/compare_29s.R")
source("29_sides/position_shares.R")
folder <- Sys.getenv("BAP1_SIDE_OMISSIONS")
id <- c("scope","region","where")
side_check("29s25_pooled","side_contribution_effects.tsv",c(id,"zero","age","metric"),
  c("loci","any_zero","n_control","n_mutant"),c("estimate","chr_lo","chr_hi","sample_min","sample_max"))
side_check("29s25_pairs","side_contribution_pairs.tsv.gz",c(id,"age","control","mutant"),signs=amount_metrics)
side_check("29s25_loci","side_contribution_loci.tsv.gz",c(id,"age","id"))
terms <- new("side_contribution_loci.tsv.gz")
previous <- old("side_contribution_loci.tsv.gz")
key <- c(id,"age","id")
setorderv(terms,key)
setorderv(previous,key)
direction <- rbindlist(lapply(c("gene_fraction_pp","contribution_within","contribution_amount"),function(field) {
  a <- terms[[field]]
  b <- previous[[field]]
  i <- which(sign(a)!=sign(b))
  if (!length(i)) return(NULL)
  cbind(terms[i,..key],field=field,value=a[i],expected=b[i])
}))
cat(nrow(direction),"local component sign changes\n")
if (nrow(direction)) {
  print(direction[,.(n=.N,magnitude=max(abs(c(value,expected)))),by=field])
  write_precise(direction,"verification/chromatin/fields/29s25_locus_direction.tsv")
  stopifnot(max(abs(c(direction$value,direction$expected)))<1e-12)
}
fits <- readRDS(file.path(out,"side_omissions.rds"))
table <- list()
for (label in names(fits)) {
  pair <- strsplit(label,".",fixed=TRUE)[[1L]]
  for (test in names(fits[[label]])) {
    z <- strsplit(test," ",fixed=TRUE)[[1L]]
    results <- fits[[label]][[test]]
    for (age in names(results)) for (kind in c("jack","omit")) {
      x <- as.data.table(results[[age]][[kind]])
      setnames(x,amount_metrics)
      table[[length(table)+1L]] <- cbind(scope=pair[1L],region=pair[2L],where=z[1L],
                 zero=z[2L],age=age,kind=kind,deleted=seq_len(nrow(x))-1L,x)
    }
  }
}
checks <- rbindlist(table)
compare_tables("29s25_deletions",checks,record(folder,"omissions.tsv.gz"),c(id,"zero","age","kind","deleted"),
               amount_metrics,atol=2e-10,rtol=2e-8,thresholds=setNames(as.list(rep(0,5L)),amount_metrics))
limits <- c("estimate","low","high","unpaired_low","unpaired_high","chr_low","chr_high")
side_check("29s25_fixed","side_contribution_fixed.tsv",c(id,"method","age"),"n",limits)
side_check("29s26_gene","within_contribution_fixed.tsv",c("method","age"),"n",limits)
compare_tables("29s26_gene_libraries",new("gene_high_side_samples.tsv"),
   old("redistribution_plot_samples.tsv")[region=="gene"],c("sample","region"),"measure",atol=2e-10)
keys <- c("scope","region","other","zero")
side_check("29s27_effects","side_redistribution_effects.tsv",c(keys,"age"),c("n","n_all"),limits)
side_check("29s27_profiles","side_redistribution_samples.tsv.gz",c(keys,"age","sample"),c("n","n_all"),"measure")
compare_tables("29s27_unsupported",new("side_redistribution_unsupported.tsv"),
              old("side_redistribution_unsupported.tsv"),keys)
# Distinct formulations for the same contrasts must agree.
pooled <- new("side_contribution_effects.tsv")[metric=="total"]
raw <- new("side_raw_inference.tsv.gz")[mode=="map30" & driver=="k36me2" & model=="local" &
                                         frac==.25 & measure=="ratio"]
i <- raw[pooled,on=id,which=TRUE]
expected <- ifelse(pooled$age=="early",raw$early[i],
            ifelse(pooled$age=="adult",raw$adult[i],raw$interaction[i]))
stopifnot(!anyNA(i),max(abs(expected-pooled$estimate))<1e-8)
fixed <- new("side_contribution_fixed.tsv")[region==where]
observed <- new("side_redistribution_effects.tsv")[other=="none"]
j <- fixed[observed,on=c("scope","region","method"="zero","age"),which=TRUE]
stopifnot(!anyNA(j),max(abs(observed$estimate-fixed$estimate[j]))<1e-8)
genes <- new("within_contribution_fixed.tsv")[method=="half"]
older <- fread("29_coding/tables/within_contribution_initial_summary.tsv")[
         match=="sequence" & zero=="half" & subset=="all" & metric=="fixed_fraction"]
stopifnot(all(abs(genes$estimate[match(older$outcome,genes$age)]-older$estimate)<1e-8))
cat(nrow(pooled),"pooled,",length(j),"fixed side and",nrow(older),"gene estimates cross-checked\n")

