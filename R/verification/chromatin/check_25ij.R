# Rscript verification/chromatin/check_25ij.R
# Candidate IDs, counts, signs and rounded displays are exact.
# Allow 1e-11 for full-precision double log ratios and for re-reading
# the verifier's Hox area fraction from a decimal table.
source("verification/chromatin/compare_printed.R")
source("22_ubiquitin/bin_annotations.R")
xdir <- "25_assays/tables/direction"
hdir <- "25_assays/tables/hox"
audit <- "../reviews/opus_audit"
rederive <- file.path(audit,"rederive_offsets_background")
delegate <- file.path(audit,"code_delegates_2")
a <- file.path(rederive,"results")
v <- file.path(rederive,"verify/results")
d <- file.path(delegate,"results")
w <- file.path(delegate,"verify/results")
input <- function(name) fread(file.path(xdir,paste0(name,".tsv")),na.strings="NA",integer64="double",
                              colClasses=list(character="date"))
shares <- input("shares")
effects <- fread(file.path(xdir,"effects.tsv"))
bias <- fread(file.path(xdir,"strand_bias.tsv"))
contrasts <- fread(file.path(xdir,"paired_changes.tsv"))
legacy <- c(full="full",forward="fwd_r1 half",reverse="rev_r1 half",historical="opus TLEN>0 file")
vars <- c("quiet","me3_only","active","ov_up","ov_down","hox")
S <- shares[assay!="H3K27ac_P12" & version %in% names(legacy)]
S[,version:=unname(legacy[version])]
compare_printed("25i_versions",S[,c("assay","sample","genotype","pair","version","rows",vars,"n"),with=FALSE],
   file.path(d,"half_fragments_shares.tsv"),c("sample","version"),"%.6g",vars)
E <- effects[assay!="H3K27ac_P12" & version %in% names(legacy)]
E[,version:=unname(legacy[version])]
compare_printed("25i_effects",E[,c("assay","pair","version",vars),with=FALSE],
   file.path(d,"half_fragments_effects.tsv"),c("assay","pair","version"),"%.5f",vars)
compare_printed("25i_bias",bias[assay!="H3K27ac_P12",c("assay","sample",vars),with=FALSE],
   file.path(d,"half_fragments_orientation_bias.tsv"),"sample","%.5f",vars)
z <- contrasts[assay!="H3K27ac_P12" & class %in% c(class_names[1:7],"quiet"),
               .(assay,pair,cls=class,full,half=historical,diff=half_minus_full)]
compare_tables("25i_change",z,file.path(a,"half_fragments_effects.tsv"),c("assay","pair","cls"),
               c("full","half","diff"),1e-11,thresholds=list(full=0,half=0))
f1 <- effects[assay=="H2AK119ub_P12" & version %in% c("historical","full"),
              c("pair","version",class_names[1:7]),with=FALSE]
f1[,source:=ifelse(version=="historical","half","full")]
f1[,pair:=as.integer(sub(".*_p","",pair))]
compare_tables("25i_p12",f1[,!c("version")],file.path(v,"f1_p12ub_pair_effects.tsv"),c("pair","source"),
               class_names[1:7],1e-11)
ring <- shares[assay=="RING1B_adult" & version %in% c("historical","full")]
test <- ring[,.(n_rows=rows,n_unique,readable=n,s_quiet_inter=quiet_inter,s_quiet_genic=quiet_genic,
  s_flank=flank,s_ub_other=ub_other,s_active=active,s_bivalent=bivalent,s_me3_only=me3_only,s_quiet=quiet,
  s_ov_up_all=ov_up,s_ov_up_rd=rd_up,s_ov_down_all=ov_down,s_ov_down_rd=rd_down,
  s_ov_invariant_all=ov_invariant,s_ov_invariant_rd=rd_invariant,s_hox=hoxspan,sample,
  kind=ifelse(version=="historical","half","full"),genotype,date=as.integer(date),pair=sub("^.*_","",pair))]
names_old <- fread("25_assays/tables/library_key.tsv")
nm <- names_old$name[match(test$sample,names_old$library)]
test[,path:=file.path("/data2/codex/work/retained",ifelse(kind=="full","polycomb/bam_fragments","opus/fragments"),
                      paste0(ifelse(kind=="full",sample,nm),".parquet"))]
compare_printed("25i_ring",test,file.path(w,"v2_ring1b_shares.tsv"),c("sample","kind"),"%.6g",
                grep("^s_",names(test),value=TRUE))
r <- contrasts[assay=="RING1B_adult" & class %in% c(class_names[1:7],"quiet","ov_up","ov_down","hoxspan"),
    .(pair=sub("^.*_","",pair),share=paste0("s_",ifelse(class=="hoxspan","hox",
                   ifelse(startsWith(class,"ov_"),paste0(class,"_all"),class))),
      full,half=historical,half_minus_full)]
compare_printed("25i_ring_change",r,file.path(w,"v2_half_vs_full.tsv"),c("pair","share"),"%.5f")
rx <- fread(file.path(xdir,"strand_by_length.tsv"),colClasses=list(character="date"))
op <- fread("25_assays/tables/orientation.tsv.gz")
# Use distinct variables for the grouped versions to avoid name masking.
s <- rx[,.(proper=sum(pairs),disagree=sum(pairs[positive!=forward]),positive=sum(pairs[positive==1]),
           forward=sum(pairs[forward==1])),by=library]
compare_tables("25i_polarity",s,op[,.(proper=sum(proper),positive=sum(positive),forward=sum(forward),
                                    disagree=sum(disagree)),by=library],"library")
for (name in c("hox_pairs","hox_summary","hox_dates","hox_repairings")) {
  reference <- fread(file.path(a,paste0(name,".tsv")),colClasses="character")
  fresh <- fread(file.path(hdir,paste0(name,".tsv")),colClasses="character")[release=="historical"]
  if ("region" %in% names(fresh)) fresh <- fresh[region!="n_hox"]
  if ("cohort" %in% names(fresh)) fresh <- fresh[cohort=="all"]
  id <- intersect(names(reference),c("region","assay","date","ctrl","mut","pairing"))
  values <- setdiff(names(reference),id)
  fresh[,(values):=lapply(.SD,as.numeric),.SDcols=values]
  reference[,(values):=lapply(.SD,as.numeric),.SDcols=values]
  compare_tables(paste0("25j_",name),fresh[,names(reference),with=FALSE],reference,id,
      setdiff(values,grep("^n|count|negative",values,value=TRUE)),1e-11,thresholds=list(adj=0))
}
x <- fread(file.path(hdir,"hox_pairs.tsv"),colClasses=list(character="date"))[
    release=="current" & region=="hoxspan"]
ring_names <- setNames(names_old$library,names_old$name)
fresh <- x[assay %in% c("P12_me3","P12_ub","RING1B"),
           .(assay,ctrl=unname(ring_names[ctrl]),mut=unname(ring_names[mut]),raw_hox,R_hox,R_quiet,adj)]
compare_tables("25j_restored",fresh,file.path(a,"hox_full_pairs.tsv"),c("ctrl","mut"),
               c("raw_hox","R_hox","R_quiet","adj"),1e-11)
for (k in c("ub","me3")) {
  z <- x[assay==paste0("adult_",k),.(date=as.IDate(date),pair=number,e_hox_ctrl=hox_enrich_ctrl,
      e_hox_mut=hox_enrich_mut,raw_log2=raw_hox,R_hox,R_quiet,adj,quiet_raw_log2=raw_quiet)]
  compare_tables(paste0("25j_",k),z,file.path(v,paste0(k,"_adult_hox_pairs.tsv")),c("date","pair"),
                 names(z)[-(1:2)],1e-11)
}
