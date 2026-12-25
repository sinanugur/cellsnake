# Keep selection separate from numerical jobs so tolerance changes can reuse
# every replicate and the winning partition has its ordinary marker cache key.
coarse_grid <- c(0.2,0.5,0.8,1.1,1.4)

refine_grid <- function(center) {
  extra <- round(center + (-2:2)/10,1)
  sort(unique(c(coarse_grid,extra[extra>=min(coarse_grid) & extra<=max(coarse_grid)])))
}

summarize_stability <- function(result, resolution) {
  scores <- do.call(cbind,lapply(result$runs,"[[","scores"))
  support <- rowSums(!is.na(scores))
  medians <- apply(scores,1,median,na.rm=TRUE)
  medians[support<ncol(scores)/2] <- NA_real_
  weak <- is.na(medians) | medians<0.6
  clusters <- data.frame(resolution=resolution,cluster=names(result$sizes),
                         cells=as.integer(result$sizes),supported_runs=support,
                         jaccard=medians,weak=weak)
  isolated <- sum(vapply(result$runs,"[[",0,"isolated")) / sum(vapply(result$runs,"[[",0,"sampled"))
  summary <- data.frame(resolution=resolution,clusters=nrow(scores),repetitions=ncol(scores),
                        stability=median(medians,na.rm=TRUE),weak_clusters=sum(weak),
                        isolated_fraction=isolated,eligible=nrow(scores)>1L && mean(weak)<=0.2)
  list(summary=summary,clusters=clusters)
}

choose_resolution <- function(results,tolerance) {
  tab <- do.call(rbind,lapply(results,"[[","summary"))
  clusters <- do.call(rbind,lapply(results,"[[","clusters"))
  warnings <- character()
  eligible <- which(tab$eligible)
  tab$competitive <- FALSE
  if (length(eligible)) {
    cutoff <- max(tab$stability[eligible])-tolerance
    pool <- eligible[tab$stability[eligible]>=cutoff]
    tab$competitive[pool] <- TRUE
    winner <- pool[order(-tab$clusters[pool],-tab$stability[pool],tab$resolution[pool])[1]]
    tied <- pool[tab$clusters[pool]==tab$clusters[winner] & tab$stability[pool]==tab$stability[winner]]
    if (length(tied)>1L)
      warnings <- "Several candidates tied on cluster count and stability. Using the lowest tied resolution."
  } else {
    # Keep a usable result even for tiny or homogeneous inputs.
    pool <- which(tab$clusters>1L)
    if (!length(pool)) pool <- seq_len(nrow(tab))
    winner <- pool[order(abs(tab$resolution[pool]-0.8),tab$resolution[pool])[1]]
    warnings <- "No candidate passed stability checks. Using a fallback near 0.8."
  }
  tab$selected <- seq_len(nrow(tab))==winner
  chosen <- tab$resolution[winner]
  if (nrow(tab)==1L) warnings <- c(warnings,"Only one resolution was supplied.")
  else if (chosen %in% range(tab$resolution))
    warnings <- c(warnings,"Selection is at the edge of the tested range.")
  if (tab$weak_clusters[winner]>0L)
    warnings <- c(warnings,"Selected partition has weak or poorly sampled clusters.")
  if (tab$isolated_fraction[winner]>0.05)
    warnings <- c(warnings,"Over 5% of sampled cells were isolated in the subgraphs.")
  list(resolution=chosen,summary=tab,clusters=clusters,warnings=warnings)
}

# Plan only the next unknown candidates. The scheduler completes their
# receipts before we refine the grid or request markers for the winner.
auto_partitions <- function(b, clustering, seed, engine, add, root, verify) {
  options <- clustering$auto
  custom <- length(clustering$resolutions)>0L
  grid <- if (custom) clustering$resolutions else coarse_grid
  evaluate <- function(r) {
    ref <- add("cluster",b$neighbors,c(seed,list(resolution=r)),engine)
    settings <- c(seed,list(resolution=r),options[c("method","fraction","repetitions")])
    path <- add("stability",c(b$neighbors,ref),settings,engine)
    dir <- file.path(root,path)
    scores <- if (current(dir,verify)) summarize_stability(readRDS(file.path(dir,"scores.rds")),r)
    list(ref=ref,path=path,scores=scores)
  }
  results <- list()
  repeat {
    keys <- as.character(grid)
    if (anyDuplicated(keys)) fail("Resolution values too close to distinguish")
    for (i in which(!keys %in% names(results))) results[[keys[i]]] <- evaluate(grid[i])
    results <- results[keys]
    b$partitions <- vapply(results,"[[","","ref")
    b$stability <- vapply(results,"[[","","path")
    scores <- lapply(results,"[[","scores")
    if (any(vapply(scores,is.null,logical(1)))) return(b)
    choice <- choose_resolution(scores,options$tolerance)
    if (custom || !options$adaptive || !identical(grid,coarse_grid)) break
    grid <- refine_grid(choice$resolution)
  }
  b$cluster <- b$partitions[[as.character(choice$resolution)]]
  # Branch elements are exclusively cache paths, traversed by cache clean.
  attr(b,"selection") <- choice
  b
}
