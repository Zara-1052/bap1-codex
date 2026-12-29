# Rscript verification/core/reading/change_one.R
# Does editing one printed choice in VS Code update the intended outputs?
# Use two new working copies of the 14c and 96gd inputs only. The edited
# copies are isolated tests, separate from all historical measurements.
# From research/R use mariner_env with TMPDIR set to private space.
source("shared/precision.R")
home <- normalizePath(".")
evidence <- "verification/core/reading"
inputs <- read.delim(file.path(evidence,"reader_j90dj9tn","inputs.tsv"))
target <- tempfile("change_",tmpdir=Sys.getenv("TMPDIR"))
stopifnot(dir.create(target),startsWith(normalizePath(target),"/data2/bap1-r/"))
proof <- file.path(evidence,basename(target))
dir.create(proof)
cat("Proof",proof,"\n")
stage <- function(label) {
    work <- file.path(target,label)
    keep <- inputs[inputs$example==label,]
    stopifnot(nrow(keep)>0,!anyDuplicated(keep$path))
    for (file in keep$path) {
        p <- file.path(work,file)
        dir.create(dirname(p),recursive=TRUE,showWarnings=FALSE)
        stopifnot(file.copy(file,p),digest::digest(file=p,algo="sha256")==keep$sha256[keep$path==file])
    }
    work
}
edit <- function(work,section,from,to) {
    original <- readLines(section)
    stopifnot(sum(grepl(from,original,fixed=TRUE))==1L)
    revised <- sub(from,to,original,fixed=TRUE)
    stopifnot(sum(revised!=original)==1L)
    writeLines(revised,file.path(work,section))
    writeLines(revised,file.path(proof,paste0(basename(section),".txt")))
}
run_in_copy <- function(work,script,interpreter) {
    log <- file.path(home,proof,paste0(basename(script),".log"))
    where <- setwd(work)
    on.exit(setwd(where))
    status <- system2(interpreter,script,stdout=log,stderr=log,
        env=c("BAP1_WORKERS=1",paste0("HOME=",target),paste0("XDG_CACHE_HOME=",target),
              paste0("BAP1_WORK=",target,"/absent"),paste0("LAB_2=",target,"/absent")))
    cat(script,"exit",status,"\n")
    if (status) stop("Inspect ",log)
}

# 1. Only the 14c worked-example control threshold changes. The complete
# sweep already contains 50. Its fit, including the block intervals, must
# be identical to the new example. Check altered and unchanged files.
example <- "14_perturbations/section_14c_directions.R"
work14 <- stage("14c")
edit(work14,example,"minimum_control <- 10","minimum_control <- 50")
run_in_copy(work14,example,"/home/ubuntu/miniconda3/envs/cleave/bin/Rscript")
# A median can have a half-base. Retain a numeric field even if every
# displayed median in one small table happens to be an integer.
read14 <- function(name,folder=work14) {
    classes <- if (grepl("versions|metrics",name)) c(median_gene_length="numeric") else NA
    read.delim(file.path(folder,"14_perturbations/tables",name),quote="",colClasses=classes)
}
summary50 <- read14("brd4_adult_versions.tsv")
summary10 <- read14("brd4_adult_versions.tsv",home)
suffix <- c(verified="_verified",historical="",parent_id="_parent_id",strict="_strict")
for (v in names(suffix)) {
    file <- paste0("selected_direction_metrics",suffix[v],".tsv")
    grid <- read14(file)
    stopifnot(identical(grid,read14(file,home)))
    wanted <- grid[grid$panel=="brd4_loss" & grid$direction=="loss" & grid$threshold==50L &
                   grid$stage=="adult" & !grid$long_genes,]
    actual <- subset(summary50,variant==v)
    for (field in setdiff(names(actual),"variant"))
        stopifnot(identical(wanted[[field]],actual[[field]]))
}
members10 <- read14("brd4_adult_membership.tsv.gz",home)
members50 <- read14("brd4_adult_membership.tsv.gz")
keep <- members10[members10$baseline>=50,]
identity <- c("gid","variant","selected","signed_effect","bap1","block")
stopifnot(!anyDuplicated(members50[c("gid","variant")]))
for (field in identity) stopifnot(identical(keep[[field]],members50[[field]]))
excluded <- members10[members10$baseline<50 & members10$selected,]
write_precise(excluded,file.path(proof,"excluded_at_50.tsv"))
brd <- rbind(data.frame(cutoff=10L,summary10),data.frame(cutoff=50L,summary50))
print(brd[brd$variant=="verified",c("cutoff","population","n","n_concordant","conditional_difference")])
write_precise(brd,file.path(proof,"thresholds.tsv"))
stopifnot(file.copy(file.path(work14,"14_perturbations/figures/14c_brd4_mapping.pdf"),
                    file.path(proof,"threshold_50.pdf")))

# 2. Leave selection of whole genes at a fifth. Widen only the local
# tails to quarters to check the dependency on the number of positions.
# Check the new weights by counting the positions and using simple means
# in the source grid. This is an edit test, not an original analysis.
work96 <- stage("96gd")
stages <- sort(list.files("96_gene_development",pattern="^section_96gd",full.names=TRUE))
stopifnot(length(stages)==4L)
edit(work96,stages[1],"within_parts <- 5L","within_parts <- 4L")
for (file in stages) run_in_copy(work96,file,file.path(R.home("bin"),"Rscript"))
get96 <- function(name,folder=work96) read.delim(file.path(folder,"96_gene_development/tables",name))
old <- get96("positions.tsv.gz",home)
new <- get96("positions.tsv.gz")
same <- c("gene","chrom","start","source_row","ac20","gene_id","gene_rank","from_top","from_bottom")
for (field in same) stopifnot(identical(old[[field]],new[[field]]))
stopifnot(all(new$tail_size==new$positions%/%4L))
changes <- as.data.frame(table(fifth=old$side,quarter=new$side))
write_precise(changes,file.path(proof,"tail_membership.tsv"))
print(changes)
grid <- readRDS("38_gene_contacts/tables/grid.rds")
id <- function(t) with(t,paste(gene,chrom,start))
index <- match(id(new),id(grid))
stopifnot(!anyNA(index),!anyDuplicated(index))
pools <- get96("pool_levels.tsv")
observed <- expected <- list()
for (side in c("high","low")) {
    rows <- new$side==side
    splits <- split(index[rows],new$gene[rows])
    expected_size <- tapply(new$positions,new$gene,max)%/%4L
    stopifnot(all(lengths(splits)==expected_size))
    for (k in 0:15) {
        input <- function(mark) grid[[paste0(mark,k)]]
        m <- input("M")
        h <- input("H")
        t <- input("T")
        values <- list(M=m,H=h,T=t,F=100*h/(m+h),untyped=t-(m+h))
        i <- which(pools$side==side & pools$offset==k)
        stopifnot(length(i)==1L,pools$bins[i]==sum(rows),pools$genes[i]==length(splits))
        for (mark in names(values)) {
            value <- mean(vapply(splits,function(at) mean(values[[mark]][at]),0))
            observed[[length(observed)+1L]] <- data.frame(side,offset=k,mark,
                genes=length(splits),intervals=sum(rows),expected=value,reported=pools[[mark]][i])
        }
    }
}
check <- do.call(rbind,observed)
check$difference <- abs(check$expected-check$reported)
write_precise(check,file.path(proof,"pool_checks.tsv"))
# Reversing the order of multiplication and summation in equal-weight
# means can change the last bits. Allow 1e-10 points, as in 96gd0104.
stopifnot(all(check$difference<=1e-10))
cat(nrow(check),"sample values. Maximum difference",max(check$difference),"percentage points\n")
plot <- file.path(work96,"96_gene_development/figures/age_effects.pdf")
text <- system2("pdftotext",c(plot,"-"),stdout=TRUE)
bins <- format(unique(pools$bins),big.mark=",")
stopifnot(length(bins)==1L,any(grepl(paste(bins,"intervals per tail"),text,fixed=TRUE)),
          any(grepl(paste(unique(pools$genes),"genes"),text,fixed=TRUE)))
stopifnot(file.copy(plot,file.path(proof,"wider_tails.pdf")))
cat("Verified edited labels and separate outputs in",proof,"\n")
