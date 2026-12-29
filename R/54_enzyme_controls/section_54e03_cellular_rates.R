# 54_enzyme_controls/section_54e03_cellular_rates.R
# Do the two cellular assays favor the same strand within each complementary pair?
# Unit: a rate in percentage points per hour for one six-base context.
# Inputs: 54e01 signed slopes and 54e02 individual protected and total calls.
# Outputs: tables/rates/*.tsv, endpoint_profiles.rds, boundary_effects.tsv and residual.tsv.
# Working directory: research/R
# Rscript 54_enzyme_controls/section_54e03_cellular_rates.R

suppressPackageStartupMessages(library(dplyr))
source("54_enzyme_controls/enzyme_inputs.R")
counts <- read_control("counts/counts.tsv")
panel <- read_control("tet_panel.tsv")
published <- readRDS(file.path(enzyme_tables,"source_rates.rds"))
edges <- read_control("boundary.tsv")
folder <- file.path(enzyme_tables,"rates")
dir.create(folder,showWarnings=FALSE)
cosine <- function(a,b) sum(a*b)/sqrt(sum(a^2)*sum(b^2))
compare <- function(a,b) data.frame(r=cor(a,b),rc_cosine=cosine(a-a[rc],b-b[rc]),
      rmse=sqrt(mean((a-b)^2)),max_abs=max(abs(a-b)),n_close=sum(abs(a-b)<1e-7))
center <- substr(hexamers,2,5)

# 1. Pool protected and total calls over physical strands after
# orienting by motif. Compute a percentage in each replicate first.
# Positive rates mean WGBS loss (6 to 18 h) or ACE gain (0 to 12 h).
endpoints <- counts %>% group_by(scope,assay,hour,rep,gsm,hexamer) %>%
          summarize(calls=sum(calls),protected=sum(protected),.groups="drop")
stopifnot(all(endpoints$calls>0))
rates <- function(d,assay) {
  hours <- if (assay=="WGBS") c(6,18) else c(0,12)
  direction <- if (assay=="WGBS") -1 else 1
  sample_values <- list()
  for (h in hours) {
    q <- d[d$hour==h,]
    ix <- order(q$rep,q$hexamer,method="radix")
    stopifnot(all(q$hexamer[ix]==rep(hexamers,3)),all(q$rep[ix]==rep(LETTERS[1:3],each=256)))
    y <- matrix(100*q$protected[ix]/q$calls[ix],256,3,dimnames=list(hexamers,LETTERS[1:3]))
    sample_values[[as.character(h)]] <- list(rate=y,calls=rowSums(matrix(q$calls[ix],256,3)))
  }
  a <- sample_values[[1]]$rate
  b <- sample_values[[2]]$rate
  slope <- direction*(rowMeans(b)-rowMeans(a))/diff(hours)
  pairs <- list(mean=slope)
  for (i in colnames(a)) for (j in colnames(b))
    pairs[[paste0(i,j)]] <- direction*(b[,j]-a[,i])/diff(hours)
  stopifnot(max(abs(slope-rowMeans(do.call(cbind,pairs[-1]))))<1e-12)
  list(data=sample_values,pairs=pairs)
}

# 2. Compare replicate pairs only when neither library is reused.
# Opposite orientations are linked. Correlation of raw rates and
# cosine of strand differences answer two distinct questions.
profiles <- quartets <- sources <- disjoint <- agreement <- residual <- list()
for (scope in sort(unique(endpoints$scope))) {
  d <- endpoints[endpoints$scope==scope,]
  out <- panel %>% select(hexamer,rc,mcgw,mcgw_minus_rc,published_WGBS_loss_pp_per_h=loss_pp_per_h)
  out$scope <- scope
  sets <- list()
  for (assay in c("WGBS","ACE")) {
    q <- rates(d[d$assay==assay,],assay)
    for (h in names(q$data)) {
      out[[paste0(assay,"_",h,"h_pp")]] <- rowMeans(q$data[[h]]$rate)
      out[[paste0(assay,"_",h,"h_n")]] <- q$data[[h]]$calls
    }
    v <- q$pairs$mean
    out[[paste0(assay,"_pp_per_h")]] <- v
    out[[paste0(assay,"_minus_rc_pp_per_h")]] <- v-v[rc]
    sets[[assay]] <- q$pairs
    for (label in names(q$pairs)) {
      rate <- q$pairs[[label]]
      gap <- rate-rate[rc]
      for (quartet in c("all","ACGA","CCGA","CCGT")) {
        x <- gap[panel$mcgw_minus_rc==1 & (quartet=="all" | center==quartet)]
        quartets[[length(quartets)+1L]] <- data.frame(scope,assay,libraries=label,quartet,n=length(x),
             positive=sum(x>0),mean_pp_h=mean(x),median_pp_h=median(x),min_pp_h=min(x),max_pp_h=max(x))
      }
      if (assay=="ACE") agreement[[length(agreement)+1L]] <-
            data.frame(scope,libraries=label,compare(rate,sets$WGBS$mean)[1:2])
    }
    if (assay=="WGBS") for (column in c("non_CGI_84","non_CGI_72","ALL_84","ALL_72"))
      sources[[length(sources)+1L]] <- data.frame(scope,source=column,compare(v,-published[[column]]))
  }
  profiles[[scope]] <- sets
  write_precise(out,file.path(folder,paste0(scope,".tsv")))

  # 3. Remove the mean oriented gap for each central four-base
  # context to ask whether the two outer bases carry information.
  for (stage in c("raw","within_core")) for (pair in list(c("WGBS","ACE"),c("WGBS","WGBS"),c("ACE","ACE"))) {
    first <- sets[[pair[1]]]
    last <- sets[[pair[2]]]
    same <- pair[1]==pair[2]
    metric <- if (same) pair[1] else "WGBS_ACE"
    contrast <- function(x) {
      v <- x-x[rc]
      if (stage=="raw") v else v-ave(v,center,FUN=mean)
    }
    tests <- list()
    for (i in names(first)[-1]) for (j in names(last)[-1]) {
      if (same && (i>=j || substr(i,1,1)==substr(j,1,1) || substr(i,2,2)==substr(j,2,2))) next
      a <- contrast(first[[i]])
      b <- contrast(last[[j]])
      tests[[length(tests)+1L]] <- c(cosine(a,b),mean(a*b))
      if (stage=="raw" && same) disjoint[[length(disjoint)+1L]] <-
         data.frame(scope,assay=metric,pair1=i,pair2=j,r=cor(first[[i]],last[[j]]),rc_cosine=cosine(a,b))
    }
    x <- do.call(rbind,tests)
    residual[[length(residual)+1L]] <- data.frame(scope,signal=stage,comparison=metric,n_pairs=nrow(x),
       cosine_of_means=cosine(contrast(first$mean),contrast(last$mean)),mean_cross_product=mean(x[,2]),
       median_cosine=median(x[,1]),min_cosine=min(x[,1]),max_cosine=max(x[,1]))
  }
}
write_precise(bind_rows(sources),file.path(folder,"fig6a_checks.tsv"))
write_precise(bind_rows(agreement),file.path(folder,"assay_concordance.tsv"))
write_precise(bind_rows(disjoint),file.path(folder,"disjoint.tsv"))
write_precise(bind_rows(quartets),file.path(folder,"quartets.tsv"))
write_precise(bind_rows(residual),file.path(enzyme_tables,"residual.tsv"))
saveRDS(profiles,file.path(enzyme_tables,"endpoint_profiles.rds"))

# 4. Apply the extra island-edge exclusions separately. Preserve
# the first-pass profile as the source of the later neuronal model.
d <- filter(endpoints,scope=="expanded_nonCGI",assay=="WGBS")
before <- profiles$expanded_nonCGI$WGBS$mean
for (i in seq_len(nrow(edges))) {
  j <- which(d$gsm==edges$gsm[i] & d$hexamer==edges$hexamer[i])
  stopifnot(length(j)==1)
  d$calls[j] <- d$calls[j]-1
  d$protected[j] <- d$protected[j]-(edges$class_Z[i]=="Z")
}
after <- rates(d,"WGBS")$pairs$mean
change <- data.frame(hexamer=hexamers,before,after,change=after-before,
                     published=panel$loss_pp_per_h,error=abs(after-panel$loss_pp_per_h))
print(filter(change,change!=0))
print(filter(bind_rows(residual),comparison=="WGBS_ACE"))
write_precise(change,file.path(enzyme_tables,"boundary_effects.tsv"))
cat(sum(change$error<1e-7),"of 256 match the listing after the second exclusion. Wrote",folder,"\n")
