# 63_chromatin_identity/section_63j_shared_animals.R
# Does evidence from several preparations agree within a putative animal?
# Unit    One labeled group of libraries, each compared to its own same-mark reference.
# Inputs  02c mouse preparation tags and 63i / 63i2 library counts and references.
# Outputs 63_chromatin_identity/{historical,corrected}/animal_groups.tsv, tables/group_members.tsv.
# From research/R run   Rscript 63_chromatin_identity/section_63j_shared_animals.R

source("shared/precision.R")
source("63_chromatin_identity/retention.R")
source("63_chromatin_identity/pooled_odds.R")
base <- "63_chromatin_identity"
k36 <- read.delim("02_chromatin_signals/tables/k36_to_pools.tsv")
d <- read.delim(file.path(base,"tables","observations.tsv"))
data.table::setDTthreads(1L)

# 1. The preparation sheet links H3K36me2 and H3K36me3 libraries by
# mouse tag. Use the submission index to recover the actual file,
# including S8 where its genotype label conflicts with the sheet.
submission <- sub(".*index ([0-9]+) .*","\\1",k36$submitted_label)
mark <- ifelse(k36$mark=="k36me2","H3K36me2","H3K36me3")
k36$library <- vapply(seq_len(nrow(k36)),function(i) {
  hit <- d$library[d$mark==mark[i] & grepl(paste0("_i",submission[i],"_"),d$library,fixed=TRUE)]
  if (length(hit)!=1L) stop("Nonunique submission ",k36$submitted_label[i])
  hit
},"")
print(subset(k36,tag==3193,c(tag,condition,submitted_label,library)))
member <- function(name,basis,ids) data.frame(animal_group=name,basis=basis,library=ids)
animals <- lapply(sort(unique(k36$tag)),function(tag) {
  rows <- k36[k36$tag==tag,]
  name <- sprintf("K36 mouse %s (%s, prep label %s)",tag,rows$sex[1],rows$condition[1])
  member(name,"preparation sheet tag",rows$library)
})

# 2. Shared indices or dates are weaker links. Keep the assumptions
# explicit, and distinguish the post hoc July grouping from known tags.
run_sets <- list("260430 ctrl"=c(1,3,5,9),"260430 mut"=c(2,4,6,8,10,12,14),
                 "260522 ctrl1"=c(29,33,37,41),"260522 ctrl2"=c(31,35,39,43),
                 "260522 mut1"=c(30,34,38,42),"260522 mut2"=c(32,36,40,44))
for (key in names(run_sets)) {
  run <- substr(key,1,6)
  labels <- if (run=="260430") "one library per factor" else "replicate label shared across factors"
  match_index <- paste0("_i(",paste(run_sets[[key]],collapse="|"),")_")
  ids <- d$library[grepl(run,d$library) & grepl(match_index,d$library)]
  animals[[key]] <- member(paste(key,"set"),paste0("same run, ",labels," (assumed one animal)"),ids)
}
p12 <- subset(d,stage=="P12" & mark %in% c("H2AK119ub","H3K27ac","H3K27me3") & !is.na(date))
p12_name <- with(p12,paste("P12",date,sex_meta,paste0(label,rep)))
for (key in sort(unique(p12_name),method="radix")) {
  animals[[key]] <- member(key,"public metadata: same date, sex, label, replicate number (unverified)",
                           p12$library[p12_name==key])
}
animals[["July"]] <- member("2024-07-25 Cre-like controls","post hoc: same date and sex, Cre-like marker",
                             c("H2AK119ubLateCtrl3","H3K27me3LateCtrl2"))
members <- do.call(rbind,animals)
stopifnot(all(members$library %in% d$library))
write_precise(members,file.path(base,"tables","group_members.tsv"))

# 3. Count every library in the membership record. The pooled odds
# only include strata with a usable reference and nonzero test total.
combine_group <- function(group,full,flank) {
  part <- full[match(group$library,full$library),]
  states <- part[[paste0("state",flank)]]
  chosen <- states!="no_reference"
  strata <- data.frame(a=part$core,b=part[[paste0("flank_",flank)]],c=part$core_ref,
                       d=part[[paste0("flank",flank,"_ref")]])
  fit <- pooled_odds(strata[chosen,])
  data.frame(animal_group=group$animal_group[1],basis=group$basis[1],flank=flank,
    libraries=paste(part$library,collapse=","),labels=paste(sort(unique(part$label)),collapse=","),
    n_strata=fit["n"],mh_retention=fit["estimate"],lo=fit["lo"],hi=fit["hi"],
    state=retention_state(fit["lo"],fit["hi"]),
    library_states=paste(paste(part$library,states,sep=":"),collapse=","),row.names=NULL)
}
for (version in c("historical","corrected")) {
  full <- read.delim(file.path(base,version,"genotype_chromatin_full.tsv"))
  groups <- do.call(rbind,lapply(animals,function(group) {
    rbind(combine_group(group,full,"B"),combine_group(group,full,"A"))
  }))
  print(subset(groups,flank=="B",c(animal_group,n_strata,mh_retention,lo,hi,state)))
  write_precise(groups,file.path(base,version,"animal_groups.tsv"))
  cat(version,nrow(groups),"group and flank comparisons saved in",file.path(base,version),"\n")
}
