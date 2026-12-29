# Rscript verification/contacts/check_92o45.R
# Reconstruct changed endpoint memberships by point-in-range searches
# independent of 22n's whole-genome segmentation. Confirm the original
# support, interval crossings, reported changes and summary table keys.
source("verification/contacts/compare.R")
source("shared/intervals.R")
out <- "92_provenance/tables/overlay"
base <- "22_ubiquitin/tables"
folder <- file.path(out,"consequences")
fa <- "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa"
gaps <- fread("/data2/rs_256/workdir/Func_annotation_v2/mm10_gaps.bed",
              header=FALSE,select=1:3,col.names=c("chrom","start","end"))
labels <- fread(file.path(out,"coordinate_shift.tsv.gz"))[cls %in% c("up","down")]
old <- fread(file.path(base,"class_counts.tsv"))
now <- fread(file.path(out,"class_counts.tsv"))
ties <- fread(file.path(out,"midpoint_ties.tsv"))
checks <- list()
controls <- setdiff(names(old),c(grep("n_ov_",names(old),value=TRUE),"midpoint_cell_changes"))
checks$total <- check_columns(now,old,"same denominators and class counts",keys="library",fields=controls)
checks$ties <- check_columns(ties[,.(library,midpoint_bin_changes,midpoint_cell_changes=earlier_cell_changes)],
             old,"first midpoint tie test",keys="library",fields=c("midpoint_bin_changes","midpoint_cell_changes"))
stopifnot(all(ties$earlier_cell_changes+ties$became_different-ties$became_same==ties$midpoint_cell_changes))
# All historical and revised edge assignments are measured in the same
# half-open convention. A 99-base window centered on an internal base
# contains a 50-N run iff that base belongs to a run at least 50 long.
ub <- now[stage=="adult" & mark=="ub"]
candidates <- rbindlist(lapply(seq_len(nrow(ub)),function(i) {
    x <- readRDS(file.path(out,"counts",paste0(ub$library[i],".rds")))$edges
    cbind(srr=ub$srr[i],x)
}))
sites <- unique(candidates[,.(chrom,start=position,end=position+1L)])
with_flank <- sites[,.(chrom,start=start-49L,end=end+49L)]
seq <- Rsamtools::scanFa(fa,param=as_bed_ranges(with_flank))
sites[,exact_ok:=!grepl(strrep("N",50L),as.character(seq),fixed=TRUE) & !overlaps_bed(sites,gaps)]
sites[,bin_ok:={
     x <- readRDS(file.path(base,"labels",paste0(.BY$chrom,".rds")))
     x$lab[start%/%50L+1L]!=7L
},by=chrom]
sites[,position:=start]
for (k in c("up","down")) {
    beds <- labels[cls==k]
    for (snap in c(FALSE,TRUE)) {
        prior <- beds[,.(chrom,start,end)]
        current <- beds[,.(chrom,start=corrected_start,end)]
        if (snap) for (x in list(prior,current)) x[,`:=`(start=start%/%50L*50L,end=ceiling(end/50)*50L)]
        field <- paste0(k,if (snap) "_snap" else "_exact")
        sites[,(field):=as.integer(overlaps_bed(sites,current))-as.integer(overlaps_bed(sites,prior))]
    }
}
d <- merge(candidates,sites,by=c("chrom","position"))
stopifnot(nrow(d)==nrow(candidates))
write_precise(d,"verification/contacts/92o45_edges.tsv.gz")
vars <- c("exact","snap","both","readable50")
columns <- c("n_ub_up","n_ub_down","n_ub_up_any","n_ub_down_any")
results <- rbindlist(lapply(vars,function(rule) {
    usable <- if (rule %in% c("both","readable50")) d$bin_ok else d$exact_ok
    suffix <- if (rule %in% c("snap","both")) "_snap" else "_exact"
    x <- d[,.(srr,n,up=get(paste0("up",suffix)),down=get(paste0("down",suffix)))]
    x[,readable:=usable]
    x[,.(variant=rule,n_ub_up=sum(n*up*readable),n_ub_down=sum(n*down*readable),
        n_ub_up_any=sum(n*up),n_ub_down_any=sum(n*down)),by=srr]
}))
read_geometry <- function(root) fread(file.path(root,"geometry/variant_library_shares.tsv"))[order(srr,variant)]
a <- read_geometry(base)
b <- read_geometry(out)
keys <- c("srr","variant")
checks$fixed <- check_columns(b,a,"fixed geometry classes",keys=keys,fields=grep("^n_(?!ub_(up|down))",names(a),
                          perl=TRUE,value=TRUE))
predicted <- b[,..keys]
for (k in columns) set(predicted,j=k,value=b[[k]]-a[[k]])
checks$delta <- check_columns(predicted,results,"exact shifted midpoint counts",keys=keys)
# Independent reconstruction of date means from the library changes.
shares <- fread(file.path(folder,"library_effects.tsv"))[primary==TRUE & stage=="adult" &
                assay %in% c("H2AK119ub","H3K27ac","H3K4me3","H3K27me1")]
shares[,`:=`(mark=ifelse(assay=="H3K4me3",assay,paste0(assay,"Late")),quantity=paste0("ov_",overlay))]
z <- shares[,{
    contrast <- function(n) mean(log2(n[genotype=="mut"]/depth[genotype=="mut"]))-
                             mean(log2(n[genotype=="ctrl"]/depth[genotype=="ctrl"]))
    list(as_read=contrast(before),workbook=contrast(after))
},by=.(mark,date,quantity,definition)][is.finite(as_read)]
events <- fread(file.path(folder,"adult_date_effects.tsv"))
checks$dates <- check_columns(events[startsWith(quantity,"ov_")],z,"reconstructed overlays",
                      keys=c("mark","date","quantity","definition"),tolerance=1e-13)
for (name in c("unit_intervals","domain_intervals","library_intervals")) {
    x <- fread(file.path(folder,paste0(name,".tsv")))
    flip <- (sign(x$lo_old)*sign(x$hi_old)<=0)!=(sign(x$lo_new)*sign(x$hi_new)<=0)
    checks[[name]] <- check_columns(x,data.table(crossing=flip),name)
}
words <- "revisions/quoted_values.tsv"
checks$quotes <- check_columns(fread(file.path(out,"assays",words)),fread(file.path("25_assays/tables",words)),
                      "52 historical statements",keys="row")
write_comparisons(checks,"92o45.tsv")
