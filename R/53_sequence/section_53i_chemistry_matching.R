# 53_sequence/section_53i_chemistry_matching.R
# Are local associations explained by control levels or the surviving sample?
# Unit: two or more CpGs in the same 500 bp window and chemistry bin.
# Inputs: 53g selection and sequence grid, 01c calls, 53d predictors, 01a pool labels.
# Outputs: 53_sequence/{match,selection,full_end_match}/chr*.rds and tables/*_files.tsv.
# Working directory: research/R
# Rscript 53_sequence/section_53i_chemistry_matching.R

source("53_sequence/control_cells.R")
root <- "53_sequence"
tables <- file.path(root,"tables")
stages <- c("match","selection","full_end_match")
for (stage in stages) dir.create(file.path(root,stage),recursive=TRUE,showWarnings=FALSE)
pools <- dna_pools()
scores <- read_preferences()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. Restrict the large count arrays to the union of the comparisons.
# Physical window IDs remain the same. This includes the sensitivity
# that restores the last base of each protein-coding gene.
analyze_chromosome <- function(chr) {
  q <- word_population(chr)
  changes <- readRDS(file.path(root,"populations",paste0(chr,".rds")))$full_end
  want <- group_table(q$masks)$group %in% c(basic_regions,age_regions)
  eligible <- Reduce("|",c(q$masks[want],changes))
  take <- which(eligible[q$region])
  q$sub <- q$sub[take]
  region <- q$region[take]
  x <- scores$profiles["primary",q$code[take]+1L, ]
  y <- lab_measurements(chr,q)
  primary <- audit <- extra <- list()

  # 2. Use only independent screens for the two ages. The four folds
  # also supply chemistry bins for the marker-defined populations.
  for (i in 1:4) {
    split <- age_screens[i]
    roles <- age_roles(age_folds$early[i],age_folds$late[i],pools)
    groups <- c(basic_regions,age_regions)
    masks <- q$masks[paste0(groups,ifelse(groups %in% basic_regions,"00",split))]
    names(masks) <- groups
    masks$full_low <- changes$P20_low00
    masks$full_high <- changes$P20_high00
    members <- lapply(masks,function(flag) which(flag[region]))
    for (spec in chemistry_rules) {
      bin <- chemical_bin(y,roles,spec)
      if (chr=="chr1" && split=="11" && spec=="both_T_and_H") {
        j <- head(members$gain_both,12)
        print(data.frame(pos=q$grid[q$sub[j]],window=region[j],bin=bin[j]))
      }
      for (group in names(members)) {
        keep <- members[[group]]
        if (!length(keep)) next
        block <- shared_cells(region,bin,keep)
        if (!block$cells) next
        j <- block$use
        stat <- within_moments(x[j, ,drop=FALSE],y[j, ,drop=FALSE],block$cell)
        stopifnot(block$cells>=block$tiles,block$dyads>=2*block$cells,abs(stat[10,10]-block$cells)<1e-5)
        meta <- data.frame(source="lab",version="primary",spec,group,split,tiles=block$tiles,
                           dyads=block$dyads,cells=block$cells)
        if (startsWith(group,"full_")) {
          meta$group <- sub("^full_","P20_",group)
          extra[[length(extra)+1L]] <- list(meta=meta,matrices=list(stat))
        } else primary[[length(primary)+1L]] <- list(meta=meta,matrices=list(stat))

        # 3. In the eight response groups, separate the changed windows,
        # changed sites, changed weights and final chemistry adjustment.
        if (!group %in% audit_regions || !spec %in% chemistry_rules[1:5]) next
        parts <- decompose_selection(x,y,region,keep,block)
        stopifnot(all(abs(parts$matrices$within-stat)<=1e-7+1e-8*abs(stat)))
        compare <- meta[rep(1L,4), ]
        compare$version <- names(parts$matrices)
        compare$cells[1:2] <- block$tiles
        compare$dyads[1] <- parts$n
        audit[[length(audit)+1L]] <- list(meta=compare,matrices=unname(parts$matrices))
      }
    }
    cat(chr,split,"processed",length(primary),"primary cells across rules\n")
  }
  # Preserve the separate order of the selection audit's stored rows.
  keys <- vapply(audit,function(a) {
    r <- a$meta[1, ]
    1000*match(r$split,age_screens)+10*match(r$spec,chemistry_rules)+match(r$group,audit_regions)
  },0)
  audit <- audit[order(keys)]
  list(match=save_moments(primary,chr,file.path(root,"match")),
       selection=save_moments(audit,chr,file.path(root,"selection")),
       full_end_match=save_moments(extra,chr,file.path(root,"full_end_match")))
}
parts <- parallel::mclapply(paste0("chr",1:19),analyze_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
for (stage in stages) {
  files <- dplyr::bind_rows(lapply(parts,"[[",stage))
  write_precise(files,file.path(tables,paste0(stage,"_files.tsv")))
  cat(stage,sum(files$n),"weighted comparisons in",root,"\n")
}
