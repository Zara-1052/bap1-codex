# Rscript verification/external/check_68nb01.R
# Compare candidate designs against independently replayed originals
# built from their own verified input panel. Exact indices and strict
# flags. Allow 1e-11 near zero plus 1e-12 relative for differences
# in population SD, logs, means and multiplication order.
source("verification/external/nano_compare.R")
source("68_response/local_response.R")
legacy <- reticulate::import_from_path("response_inputs","verification/external",convert=FALSE)
fields <- unlist(reticulate::py_to_r(legacy$load_designs()),use.names=FALSE)
stopifnot(identical(fields,c(response_terms,added_terms)))
checked <- read_tsv(file.path(response_tables,"validation_sites.tsv"))
stopifnot(all(checked$site==as.integer(reticulate::py_to_r(legacy$site_ids()))))
d <- tail_sites()
profile <- read_preferences()
strict <- strict_sites(d,profile)
differences <- membership <- sign_events <- list()
for (j in 1:19) {
  i <- which(d$chrom==j)
  expected <- reticulate::py_to_r(legacy$chromosome(j))
  stopifnot(all(i==expected$rows),all(strict[i]==expected$strict),all(d$region[i]==expected$tile),
       all(d$words[i]==expected$word))
  external <- external_scores(d,i,profile)
  for (key in age_screens) {
    check <- reticulate::py_to_r(legacy$design(key))
    actual <- cbind(site_table(d,i,key,external),external$additional)
    stopifnot(identical(colnames(actual),fields),identical(dim(check$values),dim(actual)))
    error <- abs(actual-check$values)
    at <- cbind(max.col(t(error),ties.method="first"),seq_along(fields))
    flips <- sign(actual)!=sign(check$values)
    if (any(flips)) {
      events <- which(flips,arr.ind=TRUE)
      idx <- i[events[,1]]
      # Use exact integer cross-products to test cancellation between
      # mice for the H component. Order plus then minus in each mouse.
      side <- function(id,field) as.numeric(d$raw[idx,2*id-1,,field]+d$raw[idx,2*id,,field])
      obs <- function(id) {
        h <- side(id,"H")
        n <- h+side(id,"M")+side(id,"C")
        a <- seq_along(idx)
        b <- a+length(idx)
        data.frame(gap=h[a]*n[b]-h[b]*n[a],den=n[a]*n[b])
      }
      a <- obs(1); b <- obs(2)
      stopifnot(max(a$den*b$den)<2^53)
      rational <- a$gap*b$den+b$gap*a$den
      sign_events[[length(sign_events)+1L]] <- data.frame(chrom=autosomes[j],pos=d$pos[idx],
               split=key,field=fields[events[,2]],current=actual[events],reference=check$values[events],
               H2=a$gap,den2=a$den,H3=b$gap,den3=b$den,exact_sum_numerator=rational)
    }
    differences[[paste(j,key)]] <- data.frame(chrom=autosomes[j],split=key,field=fields,n=nrow(actual),
        changed=colSums(error!=0),failed=colSums(error>1e-11+1e-12*abs(check$values)),max_abs=error[at],
        sign_changes=colSums(flips),largest_sign_change=apply(abs(actual)*flips,2,max),
        position=d$pos[i[at[,1]]],current=actual[at],reference=check$values[at],row.names=NULL)
    k <- 0L
    for (group in response_sets) for (limit in c(FALSE,TRUE)) {
      keep <- d$masks[i,paste(group,key,sep="_")]
      if (limit) keep <- keep & strict[i]
      ids <- retained_pairs(which(keep),d$region[i])
      k <- k+1L
      # The strict logical vector inherits the 8-mer names from the
      # score lookup. Check these and the integer positions separately.
      if (!is.null(names(ids))) stopifnot(all(names(ids)==profile$words[expected$word[ids]+1L]))
      selected <- which(check$include[,k])
      if (!identical(unname(ids),selected)) {
        print(list(chr=j,key=key,group=group,strict=limit,extra=head(setdiff(ids,selected)),
                   absent=head(setdiff(selected,ids))))
        stop("Different ordered positions")
      }
      membership[[length(membership)+1L]] <- data.frame(chrom=autosomes[j],split=key,group,strict=limit,
                       input=length(i),selected=length(ids),excluded=length(i)-length(ids))
    }
  }
  cat(autosomes[j],length(i),"rows per split\n")
}
events <- dplyr::bind_rows(sign_events)
print(events)
write_precise(events,"verification/external/68nb01_signs.tsv")
records <- dplyr::bind_rows(differences)
write_precise(records,"verification/external/68nb01_design.tsv.gz")
write_precise(dplyr::bind_rows(membership),"verification/external/68nb01_membership.tsv")
print(records[which.max(records$max_abs),])
print(colSums(records[c("n","changed","failed","sign_changes")]))
stopifnot(sum(records$failed)==0)
