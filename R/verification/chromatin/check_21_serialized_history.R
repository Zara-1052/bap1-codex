# verification/chromatin/check_21_serialized_history.R
# Did the arithmetic replay account for the earlier recorded differences
# and recover both run-based and number-based releases?
# Unit: a chromosome and a split definition, then one changed field.
# Inputs: check_21_serialization.R output, archived release digests and
# the earlier direct comparison records. Outputs: summarized evidence
# under verification/chromatin/history/serialization/<label>/.
# From research/R
# Rscript verification/chromatin/check_21_serialized_history.R

source("verification/chromatin/compare_tables.R")
source("shared/precision.R")
source("21_variant/arm_measurements.R")
folder <- "verification/chromatin"
run <- Sys.getenv("BAP1_SERIAL_RUN","run1")
destination <- file.path(folder,"history/serialization",run)
reference <- "../investigations/asymmetry/results"
chromosomes <- paste0("chr",1:19)
stopifnot(dir.exists(destination))

# 1. Independently rejoin all four manifest tables on their actual keys ----
# A byte hash checks a serialized product. It does not establish
# independent counting upstream of its input measurements.
observed <- registered <- list()
for (target in c("anchor","grid")) {
  filenames <- file.path(destination,target,paste0(chromosomes,"_manifest.tsv"))
  observed[[target]] <- rbindlist(lapply(filenames,fread))
  file <- if (target=="grid") "grid_sources.tsv" else "contrasts_manifest.tsv"
  current <- fread(file.path(reference,file))
  previous <- fread(file.path(reference,"number_splits",file))
  registered[[target]] <- rbindlist(list(run=current,number=previous),idcol="version")[,.(version,chrom,size,sha256)]
}
x <- rbindlist(observed,idcol="target")
y <- rbindlist(registered,idcol="target")
keys <- c("target","version","chrom")
stopifnot(nrow(x)==76L,all(x$exact),!anyDuplicated(x,by=keys),all(x$bytes==x$expected_bytes),
          all(x$sha256==x$expected_sha256))
compare_tables("serialized",x[,.(target,version,chrom,size=bytes,sha256)],y,keys,directory=destination)
summary <- x[,.(chromosomes=.N,rows=sum(rows),fields=unique(fields),
                 stored_cells=sum(as.double(rows)*fields),bytes=sum(as.double(bytes)),
                 native_changes=sum(native_changes),exact=sum(exact)),by=.(target,version)]
fwrite(x,file.path(destination,"complete_releases.tsv"),sep="\t")
fwrite(summary,file.path(destination,"summary.tsv"),sep="\t")
print(summary)

# 2. Distinguish the two sets of split-specific columns ----
# The paired release crosses two library partitions without changing
# the chosen regions. Only the A and B terms of Zac and Zub can differ.
differences <- list()
for (target in c("anchor","grid")) {
  files <- file.path(destination,target,paste0(chromosomes,"_differences.tsv"))
  d <- rbindlist(lapply(files[file.exists(files)],fread))
  alternate <- startsWith(d$quantity,"number_")
  affected <- grepl("^(zac|zub)_[AB](ctrl(mean)?)?$",d$quantity)
  stopifnot(all(grepl("^number_(zac|zub)_[AB](ctrl(mean)?)?$",d$quantity[alternate])))
  numbered <- copy(d[!affected])
  numbered[,quantity:=sub("^number_","",quantity)]
  by_version <- rbindlist(list(run=d[!alternate],number=numbered),idcol="version")
  stopifnot(all(by_version$R_native!=by_version$ordered_numpy),
            all(by_version$sign_changed==(sign(by_version$R_native)!=sign(by_version$ordered_numpy))))
  fields <- if (target=="anchor") c("chrom","reference","center","id","band") else c("chrom","start","arm_kb")
  stopifnot(!anyDuplicated(by_version,by=c("version",fields,"quantity")))
  write_precise(by_version,file.path(destination,paste0(target,"_precision.tsv")))
  differences[[target]] <- by_version
}
all_changes <- rbindlist(differences,fill=TRUE,idcol="target")
tallies <- all_changes[,.(number_changes=.N),by=.(target,version,chrom)]
matched <- merge(x,tallies,by=keys,all=TRUE)
matched[is.na(number_changes),number_changes:=0L]
stopifnot(all(matched$native_changes==matched$number_changes))
comparison <- all_changes[,.(cells=.N,maximum=max(abs(change)),sign_changes=sum(sign_changed)),
                          by=.(target,version,operation)]
write_precise(comparison,file.path(destination,"arithmetic.tsv"))
print(comparison)
print(all_changes[sign_changed==TRUE])

# 3. The initial reports were written with 15 significant digits.
# Both sides were float32, so convert each recorded endpoint back to
# that representation and compare exactly, without a numerical tolerance.
previous <- fread(file.path(folder,"21c_records.tsv"))[
  ,.(chrom,id,center,reference,band,quantity=field,R_native=single_precision(computed),
     ordered_numpy=single_precision(archived))]
current <- differences$anchor[version=="run",names(previous),with=FALSE]
compare_tables("original_anchor_changes",current,previous,
               c("chrom","id","center","reference","band","quantity"),directory=destination)
previous <- rbindlist(lapply(chromosomes,function(chr) {
  fread(file.path(folder,"fields",paste0("21h_records_",chr,".tsv")))[
    ,.(chrom,start,arm_kb,quantity=field,R_native=single_precision(calculated),
       ordered_numpy=single_precision(archived),sign_changed=sign_change)]
}))
current <- differences$grid[version=="run",names(previous),with=FALSE]
compare_tables("original_grid_changes",current,previous,c("chrom","start","arm_kb","quantity"),
               directory=destination)
cat("Each earlier changed value and its key recovered. Native R estimates are unchanged.\n")
