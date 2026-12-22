# Memberships use one-based subject, feature and feature-time indices.
# The point index for time t in feature j is 40*(j-1) + t.
true_clusters <- function(data) {
  lapply(seq_len(ncol(data$U)), function(k) {
    point <- which(abs(data$V[k, ]) > 1e-12)
    list(subject = which(data$U[,k] != 0),
         feature = unique((point-1L) %/% data$d + 1L), points = point)
  })
}

# This reference set was used by the older TriCluster scoring program only.
historical_tri_reference <- function(data) {
  width <- data$p/4
  size <- if (data$structure=="overlap") ceiling(1.5*width) else width
  lapply(0:3,function(i) {
    f <- sort((i*width + seq_len(size)-1) %% data$p + 1)
    ends <- rep(c(20L,40L,20L,40L,20L),length.out=length(f))
    pt <- unlist(Map(function(j,b) (j-1L)*40L + 2L:b, f, ends),use.names=FALSE)
    list(subject=which(data$U[,i+1] != 0), feature=f, points=pt)
  })
}

# Intersections of product sets factor across the two axes. This avoids
# constructing a sample-by-feature-by-time array for every cluster.
score_level <- function(estimates, truth, fields) {
  if (!length(estimates)) return(c(relevance=0, recovery=0, fscore=0, best_f1=0))
  sizes <- function(collection) vapply(collection,function(x) prod(lengths(x[fields])),numeric(1))
  count <- outer(sizes(estimates),sizes(truth),"+")
  h <- vapply(truth,function(y) vapply(estimates,function(x) {
    prod(vapply(fields,function(f) sum(x[[f]] %in% y[[f]]),numeric(1)))
  },numeric(1)),numeric(length(estimates)))
  dim(h) <- dim(count)
  J <- h / pmax(1,count-h)
  rel <- mean(apply(J,1,max))
  rec <- mean(apply(J,2,max))
  score <- if(rel+rec==0) 0 else 2*rel*rec/(rel+rec)
  c(relevance=rel,recovery=rec,fscore=score,best_f1=mean(apply(2*h/pmax(1,count),1,max)))
}

score_clusters <- function(method,data,clusters) {
  fields <- list(sample="subject",feature="feature",subinterval="points",
                 bicluster=c("subject","feature"),tricluster=c("subject","points"))
  available <- if(method=="MFPCA-Kmean") "sample" else if(method %in% c("TriCluster","Sparse CP","Tri-SfSVD"))
    names(fields) else c("sample","feature","bicluster")
  limits <- c(subject=data$n,feature=data$p,points=data$p*data$d)
  for (cl in clusters) for (field in unique(unlist(fields[available]))) {
    v <- cl[[field]]
    stopifnot(!is.null(v),is.numeric(v),!anyNA(v),!anyDuplicated(v),
              all(v==floor(v)),all(v>=1 & v<=limits[[field]]))
  }
  truth <- true_clusters(data)
  old_truth <- if(method=="TriCluster") historical_tri_reference(data) else truth
  do.call(rbind,lapply(available,function(level) {
    r <- score_level(clusters,truth,fields[[level]])
    # In funLBM every row group occurs L times and every column group K times.
    # Repeating all groups equally leaves the mean of the best matches unchanged.
    old <- if(method=="TriCluster") score_level(clusters,old_truth,fields[[level]]) else r
    historical <- if(method %in% c("MFPCA-Kmean","TriCluster","FPCA-BC")) old[["best_f1"]] else old[["fscore"]]
    data.frame(level=level,relevance=r[["relevance"]],recovery=r[["recovery"]],
               fscore=r[["fscore"]],legacy_rule_fscore=historical)
  }))
}
