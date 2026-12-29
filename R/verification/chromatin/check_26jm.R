# verification/chromatin/check_26jm.R
# Counts, coordinates, key multiplicity, thresholds and genotype signs
# are exact. Allow 1e-12 for differences of two log2 and group means.
# Where the verifier kept only a decimal table require its exact format.
# Working directory: research/R
# Rscript verification/chromatin/check_26jm.R
source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("26_background/audit_regions.R")
root <- "26_background/tables/compartment"
study <- "../reviews/opus_audit/rederive_me3_compartment"
log_file <- function(name) readLines(file.path(study,paste0(name,".log")),warn=FALSE)
archived <- function(name) file.path(study,"results",paste0(name,".tsv"))
verification <- function(name) file.path(study,"verify/results",paste0(name,".tsv"))
support <- function(name) fread(file.path(root,"support",paste0(name,".tsv")))
active <- function(name) fread(file.path(root,"active",paste0(name,".tsv")))

# 26j. Compare the independently joined HOMER coordinates and the exact
# historical nonzero decisions. A tie split over six rows arose from
# interpolation at the 60% cut in the initial translation.
pc <- readRDS(file.path(root,"pc1.rds"))
raw <- as.data.table(read_parquet("/data2/codex/work/retained/contacts/pc1_bins.parquet",
                                  c("chrom","start","end","adult_ctrl")))
fields <- c("chrom","start","end")
compare_tables("26_pc_raw",pc[,.(chrom,start,end,adult_ctrl=ctrl)],raw,fields,
               "adult_ctrl",thresholds=list(adult_ctrl=0))
label <- fread(file.path(root,"label_checks.tsv"))
print(label[,lapply(.SD,sum),.SDcols=setdiff(names(label),"chrom")])
stopifnot(all(label$bins==label$class_agreement & label$bins==label$overlay_agreement &
              label$bins==label$distance_agreement),sum(label$bins)==49254916L,
          sum(label$multiple)==9L,sum(label$at_gap)==183L,sum(label$half)==127749L,
          sum(label$rf_max_difference)==0)
v_old <- grep("^chr",log_file("verify/logs/vlabels"),value=TRUE)
old <- fread(text=paste(v_old,collapse="\n"),header=FALSE,
             col.names=c("chrom","bins","label","without_gap"))
compare_tables("26_mask_bins",label[,.(chrom,bins,without_gap=readable-at_gap)],old[,!"label"],"chrom")
pc_cuts <- fread(file.path(root,"pc1_cuts.tsv"))
check_cuts <- rbindlist(list(
  data.table(mode="bins50",boundary=c(-1.0137,-.416,.5247,1.2553)),
  data.table(mode="qt",boundary=c(-1.0137,-.416,.5247,1.2553)),
  data.table(mode="qu",boundary=c(-1.0603,-.607,.3177,1.18)),
  data.table(mode="bins25",boundary=c(-1.0607,-.6077,.3183,1.1807))))
check_cuts[,cut:=seq_len(.N),by=mode]
pc_cuts[,cut:=seq_len(.N),by=mode]
compare_printed("26_pc_cuts",pc_cuts[,!"tied_rows"],check_cuts,c("mode","cut"),"%.4f")
fwrite(pc[base_qu!=qu | polarity!=integer_sign],"verification/chromatin/26_pc_numerical.tsv",sep="\t")
territory <- readRDS(file.path(root,"territory.rds"))
stopifnot(sum(territory$bins)==sum(label$bins))
# Check every row in the original eight-by-eight class matrices.
tlog <- log_file("logs/territory_check")
tables <- grep("opus0.*opus7",tlog)
stopifnot(length(tables)==4L)
old_tables <- rbindlist(lapply(seq_along(tables),function(i) {
  d <- fread(text=paste(trimws(tlog[tables[i]+1:8]),collapse="\n"),header=FALSE)
  data.table(version=c("std","v3")[(i-1L)%%2L+1L],definition=if(i<3L)"all" else "biomodal_bed",
    cls=rep(d$V1,each=8L),previous=rep(0:7,8L),bins=as.integer(t(as.matrix(d[,-1L]))))
}))
compare_tables("26_control_peak_options",file.path(root,"class_crosstab.tsv"),old_tables,
               c("version","definition","cls","previous"))
named <- fread(file.path(root,"gene_sources.tsv"))
anchored <- data.table(definition=c("protein_coding","all","biomodal_bed"),
                       fraction=c(.435,.5073,.4349),agreement=c(.999852,.927563,.999998))
compare_printed("26_gene_shares",named[,.(definition,fraction)],anchored[,.(definition,fraction)],
                "definition","%.4f")
compare_printed("26_gene_agreement",named[,.(definition,agreement)],anchored[,.(definition,agreement)],
                "definition","%.6f")
overlay <- territory[,.(n=sum(bins)),by=ovl]
compare_tables("26_overlay_area",overlay,data.table(ovl=0:3,n=c(46914852,912179,346454,1081431)),"ovl")
study_data <- readRDS(file.path(root,"strata.rds"))
regs <- study_data$libraries
fresh <- regs[route!="read1"]
# Retain original manifest paths for the identity check. Current inputs
# are 20b's rebuilt BAM records for the two local sets.
fresh[,path:=file.path("/data2/codex/work/retained",
     fcase(input=="public_me3","opus/fragments_me3_adult",input=="public","fragments",
       route=="half","opus/fragments",default="polycomb/bam_fragments"),
     paste0(fifelse(input=="lab_bam",review_name,srr),".parquet"))]
manifest <- fread(file.path(study,"libraries.tsv"),colClasses="character")
manifest[,pair:=as.integer(pair)]
compare_tables("26_libraries",fresh[route!="full",.(lib,assay,genotype,unit,pair,date,path)],manifest,"lib")
verify_key <- fresh[,.(assay=review_assay,name=review_name,unit=verifier_unit,path,genotype,id)]
compare_tables("26_verifier_ids",verify_key,fread(file.path(study,"verify/libraries.tsv"),colClasses="character"),"id")
row_counts <- function(path,v) {
  lines <- grep(" fragments [0-9]+ mapq30 [0-9]+ unique [0-9]+$",log_file(path),value=TRUE)
  x <- fread(text=paste(sub("^.*Z (full )?","",lines),collapse="\n"),header=FALSE)
  x[,.(review_name=V1,n_all=V3,n_q30=V5,n_unique=V7,mode=v)]
}
ref_depth <- rbind(row_counts("logs/count_fragments","old"),row_counts("logs/full_pairs_check","full"))
compare_tables("26_raw_depth",fresh[,.(review_name,n_all,n_q30,n_unique,
   mode=fifelse(route=="full","full","old"))],ref_depth,c("review_name","mode"))
logs <- unlist(lapply(sprintf("verify/logs/vcount_specs_part_%02d",0:3),log_file))
input_counts <- fread(text=paste(grep("unique_mapq30",logs,value=TRUE),collapse="\n"),header=FALSE)
compare_tables("26_exact_midpoints",fresh[,.(id,path,n_all,n_unique,without_gap)],
              input_counts[,.(id=V2,path=V3,n_all=V5,n_unique=V7,without_gap=V9)],"id")
sizes <- readRDS("25_assays/tables/all_counts.rds")
sizes <- sizes[library %in% regs$library & version %in% c("historical","read1","full")]
compare_tables("26_all_routes",regs[,.(library,version=fcase(route=="common","full",route=="half","historical",
    default=route),n_all,n_q30,n_unique,without_gap)],
    sizes[,.(library,version,n_all=n_raw,n_q30=n_mapq30,n_unique,without_gap=readable_total)],c("library","version"))
duplicates <- grep("mapq30_rows=",log_file("verify/logs/f1_dup_rates"),value=TRUE)
dup_ref <- fread(text=paste(gsub("(mapq30_rows|unique|dup_fraction)=","",duplicates),collapse="\n"),header=FALSE,
                 col.names=c("input_file","mapq30_rows","unique","dup_fraction"))
compare_printed("26_duplicate_rates",support("duplicate_rates")[,.(input_file,mapq30_rows,unique,dup_fraction)],
                dup_ref,"input_file","%.4f","dup_fraction")
compare_tables("26_file_identity",support("full_vs_half_identity"),archived("full_vs_half_identity"),"half")
compare_tables("26_class_support",support("class_shares_by_library"),archived("class_shares_by_library"),
               c("lib","cls"),"share",1e-12)
for (level in c("date_or_unit","numbered_pair")) {
  name <- paste0("class_effects_by_",level)
  compare_tables(paste0("26_",name),support(name),archived(name),
    c("assay","cls",if (level=="date_or_unit") "unit" else "pair"),
    "log2_mut_ctrl",1e-12,thresholds=list(log2_mut_ctrl=0))
}
name <- "f1_class_share_half_vs_full"
compare_printed("26_half_shares",support(name),verification(name),"half","%.6g",
                exact=c("unique_half","unique_full"))
name <- "f1_class_effects_half_vs_full"
compare_printed("26_half_effects",support(name),verification(name),c("assay","unit","cls"),"%.6f")
name <- "a_me3_cell_shares_by_library"
compare_tables("26_activelibs",active(name),archived(name),c("lib","definition"),c("share_up","share_none"),1e-12)
name <- "a_me3_up_vs_none_effects"
compare_tables("26_activepairs",active(name),archived(name),c("definition","pairing","unit"),
               c("up","none","up_minus_none"),1e-12,thresholds=list(up=0,none=0,up_minus_none=0))
name <- "a_me3_up_vs_none_summary"
compare_tables("26_active_summary",active(name),archived(name),c("definition","pairing"),
               c("mean_up","mean_none"),1e-12)
name <- "a_library_shares"
compare_tables("26_activeexact",active(name),verification(name),"name",c("s_up","s_none","sx_up","sx_none"),1e-12)
compare_printed("26_active_all",active("a_effects"),verification("a_effects"),
                c("definition","pairing","unit"),"%.6f")
compare_printed("26_active_source",active("a_compare"),verification("a_compare"),"unit","%.6f")
compare_printed("26_me3_pairs",active("f3_pairing"),verification("f3_pairing"),c("pairing","pair"),"%.4f")
cat("Verified",sum(fresh$n_all),"records over",nrow(fresh),"registered historical and two-mate files\n")
