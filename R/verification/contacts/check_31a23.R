# Rscript verification/contacts/check_31a23.R
# Require exact fit keys, six input measurements, rounded P and BH decisions,
# interval membership and all projected panel inputs. At most 1e-12 for
# model arithmetic on the historical unrounded reference and signed residues
# of exact zero contrasts. List every printed residual difference separately.
source("verification/contacts/compare.R")
out <- "verification/contacts"
folder <- "31_panels/tables/homer"
lab <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"hic/cool/paper")
mariner <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),"mariner_hi-c/tads/tad-pc-analysis/inputs")
models <- fread(file.path(folder,"models.tsv"))
samples <- c(paste0("ctrl_M",1:3),paste0("mut_M",1:3))
key <- c("id","chrom","start","end")
check <- residues <- versions <- list()
for (k in seq_len(nrow(models))) {
    spec <- models[k]
    if (spec$edition=="bed") next
    name <- paste(spec$edition,spec$age,spec$assay,sep="_")
    first <- readRDS(file.path(folder,paste0(name,".rds")))
    pc <- spec$assay=="PC1"
    paper <- spec$edition=="paper"
    if (paper) {
        path <- spec$source
    } else {
        name_out <- if (pc) "diffcompartments.txt" else "Bap1.diff.tad.txt"
        path <- file.path(dirname(spec$source),name_out)
    }
    sha <- digest::digest(file=path,algo="sha256")
    versions[[name]] <- data.table(name,path,sha)
    if (!paper && spec$age=="P13") {
        duplicate_file <- file.path(mariner,"old",basename(path))
        duplicate_input <- file.path(mariner,"old",basename(spec$source))
        stopifnot(sha==digest::digest(file=duplicate_file,algo="sha256"),
             spec$sha256==digest::digest(file=duplicate_input,algo="sha256"))
    }
    last <- if (pc) 28L else 19L
    reference <- fread(path,header=TRUE,select=c(1:4,(last-8L):last))
    setnames(reference,c(key,samples,"coefficient","p","q"))
    reference[,call := q<.05 & (pc | abs(coefficient)>=.1)]
    if (paper) {
        first[,coefficient := difference_print]
        first[,p := p_print]
        first[,q := q_print]
        # At an exact zero the QR implementation can leave a different
        # signed residue. Distinguish this from a true direction change.
        earlier <- reference[first,on=key,coefficient]
        idx <- which(earlier!=first$coefficient)
        if (length(idx)) {
            residues[[name]] <- cbind(data.table(name,original=earlier[idx]),
                 first[idx,.(id,chrom,start,end,shift,coefficient,p,q,call)])
            if (pc) stopifnot(all(first$shift[idx]==0),all(first$q[idx]==1))
        }
    }
    check[[name]] <- check_columns(first,reference,name,key,tolerance=1e-12,
          exact=c(samples,"call",if(paper && pc) c("p","q") else character()))
    cat(name,"source rows",nrow(reference),"q calls",sum(reference$call),"\n")
}
changes <- rbindlist(residues)
print(changes[,.(n=.N,max_abs=max(abs(original-coefficient)),sign_difference=sum(sign(original)!=sign(coefficient))),by=name])
changes[,sign_changed := sign(original)!=sign(coefficient)]
write_precise(changes,file.path(out,"31a2_residues.tsv"))
write_precise(rbindlist(versions),file.path(out,"31a2_sources.tsv"))

original <- fread(file.path(lab,"Figure1_domain_remodeling/results/LIVE_tad_inclusion_volcano.csv"))
setnames(original,c("id","chrom","start","end","IR","difference","p","q","category"))
domains <- fread(file.path(folder,"domain_labels.tsv"),na.strings="NA")
check$domains <- check_columns(domains[in_figure==TRUE],original,"displayed domains",key,tolerance=1e-12)
master <- fread(file.path(lab,"reference/tads/TAD_master_autosomes.tsv"),select=c(1:4,11:16))
setnames(master,c(key,samples))
raw <- readRDS(file.path(folder,"paper_adult_IR.rds"))
check$replicates <- check_columns(raw[id %in% domains[in_figure==TRUE,id]],master,
                                  "complete inclusion records",key)
omitted <- domains[!id %in% original$id]
stopifnot(nrow(omitted)==110L,all(omitted$category=="invariant"),all(omitted$q>=.05))
# Brute-force intersection over all changed domains on each chromosome.
# This test needs no GRanges code or supplied hit list.
pairs <- list()
for (chromosome in unique(domains$chrom)) {
    tested <- domains[chrom==chromosome & category=="invariant"]
    selected <- domains[chrom==chromosome & category!="invariant"]
    for (i in seq_len(nrow(tested))) {
        z <- tested[i]
        overlap <- pmin(z$end,selected$end)-pmax(z$start,selected$start)
        usable <- overlap>0
        if (!any(usable)) next
        a <- selected[usable]
        pairs[[length(pairs)+1L]] <- data.table(comparison_id=z$id,changed_id=a$id,
            overlap_bp=overlap[usable],reciprocal=overlap[usable]/pmax(z$end-z$start,a$end-a$start))
    }
}
expected <- rbindlist(pairs)
check$pairs <- check_columns(fread(file.path(folder,"domain_pairs.tsv")),expected,
     "changed vs comparison domains",c("comparison_id","changed_id"),exact="overlap_bp",tolerance=1e-15)
stopifnot(setequal(omitted$id,expected[reciprocal>=.5,comparison_id]))
print(expected[,.(best=max(reciprocal)),by=comparison_id][,
          .(minimum=min(best),maximum=max(best)),by=.(removed=comparison_id %in% omitted$id)])

# The original panel container should match even at byte level after
# replacing both imported assignments. Compare all bin columns including
# those read independently of that container.
for (stage in c("adult","P13")) {
    table <- paste0(stage,"_compartments.rds")
    generated <- readRDS(file.path("31_panels/tables",table))
    previous <- readRDS(file.path(out,"31b_supplied",table))
    check[[stage]] <- check_columns(generated,previous,paste(stage,"autosomal transfer"),
        keys=c("chrom","start","end"),exact=setdiff(names(previous),"Difference"),tolerance=1e-12)
}
for (file in c("masking.tsv","panel_regions.rds","pc1_zero_sums.tsv")) {
    pair <- tools::md5sum(file.path(c("31_panels/tables",file.path(out,"31b_supplied")),file))
    stopifnot(length(unique(pair))==1L)
    cat("Exact release digest",file,unname(pair[1L]),"\n")
}
write_comparisons(check,"31a23.tsv")
