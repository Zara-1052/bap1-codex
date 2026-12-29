source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)

out <- "29_specificity/historical"
root <- file.path("verification/chromatin/29sp20",Sys.getenv("BAP1_EARLY_CHECK","run1"))
study <- "../investigations/polycomb"
prior <- function(id) readLines(file.path(study,"logs",paste0(id,".log")))
repeated <- function(id) readLines(file.path(root,paste0(id,".log")))
launch <- record(root,"launches.tsv")
products <- record(root,"products.tsv")
stopifnot(nrow(launch)==11L,nrow(products)==39L,all(products$identical),
          all(products$computed==products$archived),sum(launch$products)==39L,
          sum(launch$status!="succeeded")==4L)
for (i in seq_len(nrow(launch))) {
  id <- launch$label[i]
  list_version <- digest::digest(file=file.path(study,launch$source[i]),algo="sha256")
  stopifnot(list_version==launch$sha256[i],any(startsWith(prior(id),list_version)))
}
print(launch[,.(label,status,dtype_warnings,products)])

# 1. Held chromosomes were present on the full anchor panel but
# absent from the shortened input. Compare the reconstructed flags.
x <- new("held_chromosomes.tsv")
full <- readRDS("29_specificity/tables/active_arms.rds")
joint <- old("joint_sites_all.tsv.gz")
stopifnot(!"held" %in% names(joint))
compare_tables("29sp20_sites",x,full[,.(landmark,chrom,center,held)],"landmark")
stopifnot(identical(x$held,joint$chrom %in% paste0("chr",seq(3,19,4))),
          "KeyError: \"['held'] not in index\"" %in% repeated("specificity"))
stopifnot(all(products[label=="specificity",file] %in%
              products[label=="specificity_init_hold",file]))

# 2. Exact counts from the revised species report and the 29gt01
# eligible and unmatched identifiers. None of the 56 other genes
# occurs in the original P7 or P21 count matrix.
other <- new("other_taxa.tsv")
traps <- record("29_gene_timing/tables","trap_scores.tsv.gz")
unassigned <- record("29_gene_timing/tables","trap_unmatched.tsv.gz")
species <- grep("^species ",prior("laas_windows_mus"),value=TRUE)
observed <- other[,.N,by=taxon]
for (i in seq_len(nrow(observed))) {
   text <- paste0(observed$taxon[i],": ",observed$N[i])
   stopifnot(grepl(text,species,fixed=TRUE))
}
stopifnot(!any(other$present_in_counts),!any(other$GeneID %in% c(traps$geneID,unassigned$geneID)),
          nrow(other)==56L,nrow(traps)==23310L,nrow(unassigned)==790L)

# 3. The original check stopped on the first genotype and half.
# It reported six numbers per vector at six decimal places. The
# corrected check uses all four combinations and all six tracks.
scales <- new("calibration_lookup.tsv")
first <- scales[genotype=="ctrl" & selection==0]
wrong <- prior("k36_uniform")
vector <- function(label) {
  s <- grep(label,wrong,value=TRUE)
  as.numeric(strsplit(gsub(".*\\[|\\].*","",s),",")[[1]])
}
stopifnot(all(round(first$measured,6)==vector(" ACTUAL: array")),
          all(round(first$first_expected,6)==vector(" DESIRED: array")),
          all(scales$first_relative_error>1e-7),all(scales$revised_relative_error<=1e-7))
coefficients <- old("specificity_empirical.tsv")[mark=="k36me3"]
compare_tables("29sp20_scale",scales[,.(track,gt=genotype,half=evaluation,upper=measured)],
       coefficients[,.(track,gt,half,upper)],c("track","gt","half"),"upper",1e-13)

# 4. Compare the ordered interval IDs used in both source versions.
# Each version's uncompressed counts and site summaries already agree
# on all file hashes. A real BAM recount in the first private replay
# produced the inputs used in its second, cache-checking invocation.
panel <- new("rna_windows.tsv")
lab <- old("quiet_rna_counts.tsv.gz")
ordered <- new("rna_assignment.tsv")
stopifnot(sum(ordered$n)==25410L,all(ordered$same_order),all(ordered$same_group))
for (id in ordered$sample) {
  z <- lab[sample==id]
  stopifnot(identical(z$key,panel$key),identical(z$group,panel$group))
}
compare_tables("29sp20_rna",panel,unique(lab[,names(panel),with=FALSE]),"key")
stopifnot(launch[label=="verified_quiet_rna",dtype_warnings]==1L,
          launch[label=="quiet_rna_cast",dtype_warnings]==0L)
pair <- products[label %in% c("verified_quiet_rna","quiet_rna_cast")]
stopifnot(all(pair[,uniqueN(computed),by=file]$V1==1L))

# 5. Earlier location assembly stopped after testing the 760 masks.
# The separate six-pair handoff was printed at nine significant digits.
genes <- new("missing_interior_pair.tsv")
old_sites <- old("gene_location_sites.tsv.gz")
dimensions <- c("ensembl","name","landmark","promoter_ok","interior_ok","body_ok")
compare_tables("29sp20_masks",genes[,..dimensions],old_sites[,..dimensions],"ensembl")
interior <- old("gene_interiors_k36.tsv.gz")
j <- match(genes$ensembl,interior$ensembl)
early <- interior[j,.(tiles,ctrl=adult_k36me2_ctrl_main_4,mut=adult_k36me2_mut_main_4)]
compare_tables("29sp20_pair",genes[,.(ensembl,tiles,ctrl,mut)],
               cbind(ensembl=genes$ensembl,early),"ensembl",c("ctrl","mut"),1e-13)
text <- genes[,sprintf("n %d disjoint promoter %d full body %d disjoint body >=5 kb %d intersection %d",
                       .N,sum(promoter_ok),sum(body_ok),sum(interior_ok),sum(promoter_ok&interior_ok))]
stopifnot(all(vapply(c("location_check","location_six","location_both"),
                     function(id) text %in% prior(id) && text %in% repeated(id),TRUE)))
cat("All four historical stops, five amended entries, seven- versus eight-model versions,",
    "and the two RNA loads agree with the source evidence.\n")
