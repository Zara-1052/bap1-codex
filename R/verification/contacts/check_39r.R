# Confirm all retained historical and revised contact summaries, selected
# coordinates and display values. Absolute 1e-10 in log ratios covers
# differences in order when summing 100 million balanced contacts.
# Counts, pair IDs, signs and displayed rank-test summaries are exact.
source("verification/contacts/trans_checks.R")
archive <- file.path(outside,"results/trans_doe")
revised <- file.path(hic_root,"paper/Figure7_ring1b/results")
source_libraries <- fread(file.path(out,"pc1_rows.tsv.gz"))
states <- fread(file.path(out,"anchor_states.tsv.gz"))
tests <- list()
legacy_headers <- list()

# The failed column check counted a text header containing a command.
# The next replay tried to unpack two coordinate pairs as four fields.
for (stage in c("adult","P13")) {
    path <- file.path(paper_reference,"homer",paste0(stage,"_compartments.txt"))
    header <- names(fread(path,nrows=0L))
    for (g in c("ctrl","mut")) {
        id <- paste(stage,g,sep="_")
        selected <- header[grepl(paste0("/",g,"_M"),header,fixed=TRUE) &
                            grepl("PC1.bedGraph",header,fixed=TRUE)]
        raw <- fread(path,select=unique(c(header[2:3],selected)))
        setnames(raw,header[2:3],c("chrom","start"))
        valid <- selected[vapply(raw[,..selected],is.numeric,TRUE)]
        legacy_headers[[id]] <- data.table(id,matched=length(selected),numeric=length(valid),
                      first_pass=length(selected)==3L,extra=paste(setdiff(selected,valid),collapse=";"))
        stopifnot(length(valid)==3L)
        setnames(raw,valid,c("M1","M2","M3"))
        fields <- c("M1","M2","M3")
        raw <- raw[chrom %in% autosomes]
        tests[[id]] <- check_columns(source_libraries[sample==id],raw,paste("HOMER records",id),
                                     c("chrom","start"),fields=fields)
        stopifnot(!anyNA(states[[paste0(id,"_n")]]))
    }
}
header <- rbindlist(legacy_headers)
stopifnot(all(!header[startsWith(id,"P13"),first_pass]))
write_precise(header,"verification/contacts/39r1_headers.tsv")
previous <- fread(file.path("verification/contacts/39r1_first","anchor_states.tsv.gz"))
tests$pc1_mean <- check_columns(states,previous,"PC1 means preserved after terminal missing-count repair",
                              "bin_id",fields=grep("_pc1$",names(states),value=TRUE))

# All retained per-pair developmental comparisons have full keys. The
# older measured summaries are checked together with the repeated lab
# rows, which use the q_file version of the same assignments.
summary <- fread(file.path(out,"contact_summary.tsv"))[mask=="excluded"]
selection <- fread(file.path(out,"pc1_selections.tsv.gz"))[excluded==FALSE]
effects <- fread(file.path(out,"pc1_contrasts.tsv.gz"))
historical <- fread(file.path(archive,"trans_doe_summary.tsv"))
assembled <- rbind(summary,copy(summary[policy=="q_file" & endsWith(test,"_union")])[,set:=sub("^q_file_","lab_",set)])
check <- assembled[set %in% historical$set]
fields <- setdiff(names(historical),"validation_max_sorted_diff")
tests$raw <- check_columns(check,historical,"all earlier contact summaries","set",fields=fields,
                    exact=c("n_pairs","n_finite","frac_negative"),tolerance=1e-10,relative=1e-10)
actual <- function(method,period) {
    name <- if (period=="dev") "dev_ctrl_union" else paste0(period,"_geno_union")
    chosen <- selection[policy==method & test==name,pair]
    effects[tp==period & pair %in% chosen,.(c1,b1,c2,b2,dPC1,dOE,colPC1)]
}
for (path in list.files(archive,"^trans_doe_.*[.]tsv[.]gz$",full.names=TRUE)) {
    tag <- sub("^trans_doe_|[.]tsv[.]gz$","",basename(path))
    tag <- sub("[.]tsv[.]gz$","",tag)
    stage <- sub("^.*_","",tag)
    version <- sub("_[^_]+$","",tag)
    if (version=="lab") version <- "q_file"
    d <- actual(version,stage)
    tests[[tag]] <- check_columns(d,fread(path),tag,c("c1","b1","c2","b2"),tolerance=1e-10)
}

# The live CSVs omit pair identities and their row order is the order of
# an unsaved set. Compare joint triples, preserving all multiplicities.
# Sorting on contact change keeps the other two quantities linked.
for (stage in c("dev","P13","adult")) {
    d <- actual("installed",stage)
    files <- if (stage=="dev") c("F7C_trans_dev.csv","S9_trans_dOE_dev.csv") else
                          paste0("S9_trans_dOE_",stage,"cko.csv")
    for (file in files) {
        x <- d[,.(dPC1,dOE,colPC1)]
        if (startsWith(file,"S9")) x <- x[is.finite(dOE)&is.finite(dPC1)&is.finite(colPC1)]
        y <- fread(file.path(revised,file))
        setnames(y,names(y)[3],"colPC1")
        setorder(x,dOE,dPC1,colPC1)
        setorder(y,dOE,dPC1,colPC1)
        tests[[file]] <- check_columns(x,y,file,tolerance=1e-10)
    }
}

# Figure 7H uses central pixels. The earlier union was superseded so the
# original split and threshold totals serve as the earlier references.
rings <- fread(file.path(out,"ring_pairs.tsv.gz"))
ring_summary <- fread(file.path(out,"ring_selection.tsv"))
reference <- fread(file.path(archive,"fig7h_ring_counts.tsv"))
ring_summary <- rbind(ring_summary,copy(ring_summary[set=="q_file_adult_union"])[,set:="lab_union_file"])
tests$ring <- check_columns(ring_summary[set %in% reference$set],reference,"original RING1B","set",
                 fields=c("n_ring_pairs","n_finite","lost","gained","zero","median_log2"),
                 exact=c("n_ring_pairs","n_finite","lost","gained","zero"),tolerance=1e-10)
split <- fread(file.path(out,"ring_split.tsv"))
labels <- c(all="all",control="in ctrl call set",mutant="in cKO call set",
            control_only="ctrl only",mutant_only="cKO only",both="both")
old <- split[policy=="q_file",.(set=labels[selection],n=n_finite,weakened=lost,strengthened=gained,
               frac_weakened=round(fraction_weaker,3),median_log2=round(median_log2,3),
               log2_ratio_of_summed_OE=round(log2_ratio_sums,3),median_count)]
tests$earlier <- check_columns(old,fread(file.path(outside,"verify/results/v3_fig7h_split.tsv")),
                              "earlier 7H split","set")
current <- rings[policy=="installed" & age=="adult" & valid==TRUE]
current[, `:=`(fragmentMid1=mid1,fragmentMid2=mid2)]
new <- fread(file.path(snap,"F7H.csv.gz"))
tests$hits <- check_columns(current,new,"new Figure 7H",c("chr1","fragmentMid1","chr2","fragmentMid2"),
              fields=c("contactCount","oe_wt","oe_ko","log2"),tolerance=1e-10,exact="contactCount")
x <- split[policy=="installed" & !selection %in% c("control","mutant"),
           .(selection,n=n_finite,weaker=lost,stronger=gained,fraction_weaker,
             median=median_unclipped,log2_ratio_sums)]
tests$version <- check_columns(x,fread(file.path(f7,"checks/F7H.tsv")),"new 7H split","selection",
              exact=c("n","weaker","stronger"),tolerance=1e-10)
write_comparisons(tests,"39r.tsv")
