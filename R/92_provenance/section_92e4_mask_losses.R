# 92_provenance/section_92e4_mask_losses.R
# Are quiet-class changes explained by including Cre loci or blacklist intervals?
# Unit  one 50 bp bin, a counted unique midpoint, a library and collection date
# Inputs  regional labels and public midpoint assignments from 92e
# Outputs  92_provenance/tables/compartment/{cre,blacklist}_* and independent_*
# Working directory  research/R. Rscript 92_provenance/section_92e4_mask_losses.R

source("92_provenance/mask_counts.R")
out <- "92_provenance/tables/compartment"
masks <- fread(file.path(out,"mask_intervals.tsv"))
area <- readRDS(file.path(out,"class_territory.rds"))
libraries <- fread(file.path(out,"registry.tsv"),colClasses=list(character=c("unit","date")))
public <- libraries[mark=="ub" & stage=="adult"]
records <- setNames(lapply(file.path(out,"per_library",paste0(public$name,".rds")),readRDS),public$name)
cells <- fread(file.path(out,"cre_cells.tsv.gz"),colClasses=list(character="unit"))
stopifnot(nrow(public)==12,!anyDuplicated(public$name))
labels <- c(class_names,paste0("ov_",overlay_names[2:4]))
readable <- class_names[1:7]
groups <- c(readable,"quiet","outside_peaks","ov_up","ov_down","ov_invariant")

# 92e4.1  Estimate mean log shares within collection date ------------------
# All readable midpoints count toward depth. For overlay shares preserve
# hits in originally unreadable bins except in the selected exclusions.
class_effect <- function(x,fields) {
    logs <- x[,lapply(.SD,log2),.SDcols=fields]
    frame <- cbind(x[,.(date,genotype)],logs)
    d <- frame[,lapply(.SD,function(z) mean(z[genotype=="mut"])-mean(z[genotype=="ctrl"])),
            by=date,.SDcols=fields]
    d[,me3_only_minus_quiet:=me3_only-quiet]
    d
}
shares <- function(counts,tag) {
    columns <- paste0(tag,"_",labels)
    x <- copy(counts[,..columns])
    setnames(x,labels)
    denominator <- rowSums(x[,..readable])
    x[,`:=`(quiet=quiet_inter+quiet_genic,outside_peaks=quiet_inter+quiet_genic+flank)]
    for (f in groups) set(x,j=f,value=x[[f]]/denominator)
    cbind(counts[,.(public_name,date,genotype)],x[,..groups])
}
compare_mask <- function(mask_id) {
    intervals <- masks[rule==mask_id]
    section <- area[[mask_id]]
    stopifnot(nrow(intervals)==nrow(section$regions))
    bins <- as.data.table(section$regions)
    regions <- cbind(intervals,bins)
    field <- c(paste0("orig_",class_names),paste0("nocre_",class_names))
    pooled <- data.table(measure=sub("_","_bp_",field),bases=as.numeric(section$cells[field])*50)
    individual <- melt(regions,id.vars=c("ordinal","region"),measure.vars=class_names,
                variable.name="class",variable.factor=FALSE,value.name="bins")
    individual[,measure:=paste0("cre_",region,"_bp_",class)]
    territory <- rbind(pooled,individual[,.(measure,bases=bins*50)])
    # A repeated BED address is a single dictionary key in the old
    # territory report. Keep the last value assigned to that address.
    territory <- territory[!duplicated(measure,fromLast=TRUE)]
    counts <- by_region <- list()
    for (i in seq_len(nrow(public))) {
        r <- public[i]
        x <- records[[r$name]][[mask_id]]
        unique <- sum(x$cells[paste0("orig_",class_names)])
        full <- sum(x$cells[paste0("orig_",readable)])
        counts[[i]] <- cbind(data.table(public_name=r$name,date=r$date,sex=r$sex,
                     srr=r$srr,genotype=r$genotype,n_unique=unique),as.data.table(as.list(x$cells)))
        b <- as.data.table(x$regions)
        b[,`:=`(total=rowSums(b),region=intervals$region,ordinal=intervals$ordinal,
              public_name=r$name,date=r$date,genotype=r$genotype)]
        b[,frac_of_readable_total:=total/full]
        by_region[[i]] <- b
    }
    counts <- rbindlist(counts)
    before <- shares(counts,"orig")
    after <- shares(counts,"nocre")
    eff <- rbindlist(list(orig=class_effect(before,groups),nocre=class_effect(after,groups)),idcol="version")
    summary <- eff[,lapply(.SD,mean),by=version,.SDcols=c(groups,"me3_only_minus_quiet")]
    summary[,date:="mean_over_dates"]
    list(counts=counts,regions=rbindlist(by_region),territory=territory,area=regions,
         effects=rbind(eff,summary,use.names=TRUE))
}
# 92e4.2  Compare Cre alone with an independent two-blacklist removal --------
for (rule in c("cre","blacklist")) {
    result <- compare_mask(rule)
    print(result$effects[date=="mean_over_dates",.(version,quiet,me3_only,me3_only_minus_quiet)])
    for (field in c("counts","regions","territory","effects"))
        write_precise(result[[field]],file.path(out,paste0(rule,"_class_",field,".tsv")))
    if (rule=="cre") locations <- result$area
}

# 92e4.3  Count the far quiet class independently of regional row labels ----
# The separate check drops masked rows rather than moving them to class 7.
# This has a different unreadable count but the same usable denominator.
for (field in class_names) set(locations,j=field,value=locations[[field]]*50)
locations[,`:=`(bins=rowSums(.SD)/50,quiet_bp=quiet_inter+quiet_genic),.SDcols=class_names]
print(locations[,.(region,chrom,bins,quiet_bp)])
x <- cells[mark=="ub"]
all <- x[,.(n_unique_q30=sum(n)),by=name]
q <- rbind(x[,mode:="withcre"],copy(x[cre==0L])[,mode:="nocre"])
wide <- dcast(q,name+unit+genotype+mode~cls,value.var="n",fun.aggregate=sum)
far <- q[cls %in% c("quiet_inter","quiet_genic") & dist==">500kb",.(quiet_far=sum(n)),by=.(name,mode)]
wide[far,on=.(name,mode),quiet_far:=i.quiet_far]
wide[all,on="name",n_unique_q30:=i.n_unique_q30]
wide[,`:=`(quiet=quiet_inter+quiet_genic,tot=rowSums(.SD)),.SDcols=readable]
setnames(wide,c("name","unit"),c("public_name","date"))
fields <- c(readable,"quiet","quiet_far")
adjusted <- copy(wide)
for (f in fields) set(adjusted,j=f,value=wide[[f]]/wide$tot)
dates <- adjusted[,class_effect(.SD,fields),by=mode]
long <- melt(dates,id.vars=c("mode","date"),variable.name="class")
mean_effects <- dcast(long,class~mode,value.var="value",fun.aggregate=mean)
mean_effects[,shift_nocre_minus_withcre:=nocre-withcre]
fraction <- dcast(wide,public_name+genotype~mode,value.var="tot")
fraction[,removed:=1-nocre/withcre]
print(fraction[,.(mean_removed=mean(removed)),by=genotype])
print(mean_effects)
write_precise(locations,file.path(out,"independent_territory.tsv"))
write_precise(wide,file.path(out,"independent_counts.tsv"))
write_precise(dates,file.path(out,"independent_effects.tsv"))
write_precise(mean_effects,file.path(out,"independent_means.tsv"))
write_precise(fraction,file.path(out,"independent_removed.tsv"))
cat("Saved both masks and separate far-quiet counts in",out,"\n")
