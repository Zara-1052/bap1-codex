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
out <- "29_position/tables"
ties <- new("collection_ties.tsv")
proof <- new("collection_tie_proofs.tsv.gz")
cells <- new("collection_tie_counts.tsv.gz")
genes <- old("pair_shares_initial_genes.tsv.gz")
positions <- old("pair_shares_initial_positions.tsv.gz")
changes <- new("frequency_changes.tsv")
corrected <- new("corrected_gene_directions.tsv.gz")
decisions <- new("direction_decisions.tsv.gz")
stopifnot(nrow(ties)*36L==nrow(proof),all(ties$all_pairs_tied),
    all(proof$numerator==0),all(cells$bp==25000L),identical(genes$id,corrected$id))
# Prove equality independently with a common integer denominator.
# For all actual candidates the two widths are identical.
# Use the original count archive and previous pairs to avoid
# relying on the output of the rational reduction in 06c.
for (mark in c("early","adult","me1","ac")) {
  n <- old(paste0("me1_blocks_",mark,"_counts.tsv.gz"))[mode=="map30"]
  meta <- old(paste0("coding_",mark,"_libraries.tsv"),chars="collection")
  for (period in c("overall",unique(meta$collection))) {
    field <- if (period=="overall") mark else paste(mark,period,sep="_")
    candidates <- ties[marker==mark & collection==period]
    affected <- genes[abs(get(field))<1e-8,id]
    stopifnot(setequal(candidates$id,affected))
    if (!length(affected)) next
    sample <- if (period=="overall") meta else meta[collection==period]
    keys <- sample$key
    p <- positions[gene %in% affected]
    a <- n[match(p$high,block)]
    b <- n[match(p$low,block)]
    stopifnot(all(a$bp==25000L & b$bp==25000L),identical(a$id,p$gene),identical(b$id,p$gene))
    submitted <- proof[marker==mark & collection==period]
    stopifnot(nrow(submitted)==nrow(p))
    paired <- submitted[p,on=c("id"="gene","split")]
    stopifnot(all(paired$high==p$high & paired$low==p$low))
    upper <- as.matrix(a[,..keys])
    total <- upper+as.matrix(b[,..keys])
    upper[total==0] <- 1
    total[total==0] <- 2
    common <- apply(total,1L,prod)
    products <- common/total*upper
    stopifnot(max(common)*length(keys)<2^53,all(products==round(products)),
          all(as.vector(products%*%ifelse(sample$condition=="ctrl",-1,1))==0))
    stopifnot(all(corrected[id %in% affected,get(field)]==0))
    cat(mark,period,length(affected),"genes and",nrow(p),"exact zero pair differences\n")
  }
}
historical <- changes[version=="earlier",!"version"]
compare_tables("29ps06_historical_counts",historical,old("pair_shares_initial_frequencies.tsv"),
          c("marker","direction"),c("proportion","weighted","chr_low","chr_high"),1e-10)
native <- new("historical_pair_mass.tsv.gz")
stopifnot(identical(native$gene,positions$gene),all(native$split==positions$split))
cat("Recovered mass range, maximum difference",range(native$prior_mass),
      max(abs(native$prior_mass-positions$sequence_none_raw)),"\n")
stopifnot(max(abs(native$prior_mass-positions$sequence_none_raw))<1e-15)
# Match the actual historical statement and track every
# occurrence of the same reported count in the returned research tree.
sources <- c("investigations/polycomb/position_profiles.md",
     "notebook/Sources/05 - Investigations/Polycomb/Study - Polycomb - Position Profiles.md",
     paste0("notebookLM/v",1:2,"/Study - Polycomb - Collection 06.md"))
where <- rbindlist(lapply(sources,function(file) {
  text <- readLines(file.path("..",file),warn=FALSE)
  index <- which(grepl("remaining 935 have",text,fixed=TRUE))
  stopifnot(length(index)==1L,grepl("194",text[index]),grepl("322",text[index]))
  data.table(file,line=index,reported_higher_all=194,corrected_higher_all=193,
           reported_mixed=935,corrected_mixed=936)
}))
write_precise(where,"verification/chromatin/29ps06_claims.tsv")
impact <- changes[version=="change" & count!=0]
print(impact)
switched <- decisions[before!=after]
print(switched)
stopifnot(nrow(impact)==1L,nrow(switched)==1L,switched$marker=="adult",switched$direction=="higher_all",
      switched$id=="ENSMUSG00000030091",switched$name=="Nup210",switched$before,!switched$after)
# Check the original claim and the corrected interval directly.
old_names <- grep("^adult_",names(genes),value=TRUE)
old_keep <- rowSums(as.matrix(genes[,..old_names])>0)==3L
revised <- old_keep & genes$id!=switched$id
draws <- readRDS(file.path(out,"chromosome_draws.rds"))
chrom <- genes$chrom
ratio <- function(index) {
  total <- rowsum(genes$weight,chrom)[colnames(draws),1L]
  value <- rowsum(genes$weight*index,chrom)[colnames(draws),1L]
  quantile(as.numeric((draws%*%value)/(draws%*%total)),c(.025,.975),names=FALSE)
}
effect <- changes[marker=="adult" & direction=="higher_all" & version=="corrected"]
stopifnot(sum(old_keep)==194L,sum(revised)==193L,
   max(abs(ratio(revised)-c(effect$chr_low,effect$chr_high)))<1e-10)
print(effect)

