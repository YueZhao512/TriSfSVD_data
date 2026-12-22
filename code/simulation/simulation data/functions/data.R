# Shared design, input checks and conversion to subject-by-feature lists.
check_design <- function(p, structure, missing_rate, seed) {
  stopifnot(length(p)==1L, p %in% c(60,200,1000), is.numeric(p),
            length(structure)==1L, structure %in% c("nonoverlap","overlap"),
            length(missing_rate)==1L, missing_rate %in% c(0.4,0.6), is.numeric(missing_rate),
            length(seed)==1L, is.numeric(seed), seed %in% 1:100)
}

case_key <- function(p, structure, missing_rate, seed) {
  check_design(p,structure,missing_rate,seed)
  sprintf("p%d_%s_mr%02d_rep%03d",p,structure,round(100*missing_rate),seed)
}

case_file <- function(key) file.path(sub("_rep[0-9]+$","",key),paste0(key,".rds"))

design_table <- function() {
  z <- expand.grid(seed=1:100, missing_rate=c(0.4,0.6), structure=c("nonoverlap","overlap"),
                   p=c(60L,200L,1000L), KEEP.OUT.ATTRS=FALSE, stringsAsFactors=FALSE)
  z$key <- with(z, mapply(case_key, p, structure, missing_rate, seed, USE.NAMES=FALSE))
  z$file <- case_file(z$key)
  z[c("key","p","structure","missing_rate","seed","file")]
}

select_cases <- function(features, structures, missing_rates, seeds) {
  valid <- function(x, options) length(x) > 0L && all(x %in% options)
  if (!is.numeric(features) || !valid(features, c(60, 200, 1000)))
    stop("Choose feature counts from 60, 200 and 1000.")
  if (!is.character(structures) || !valid(structures, c("overlap", "nonoverlap")))
    stop('Set structures to "overlap", "nonoverlap" or both.')
  if (!is.numeric(missing_rates) || !valid(missing_rates, c(0.4, 0.6)))
    stop("Choose missing rates from 0.4 and 0.6.")
  if (!is.numeric(seeds) || !valid(seeds, 1:100))
    stop("Choose integer seeds from 1 through 100.")
  design <- design_table()
  design[design$p %in% features & design$structure %in% structures &
         design$missing_rate %in% missing_rates & design$seed %in% seeds, , drop = FALSE]
}

validate_case <- function(z, expected_key=z$key) {
  stopifnot(identical(z$key,expected_key),
            identical(z$key,case_key(z$p,z$structure,z$missing_rate,z$seed)),
            identical(dim(z$X),c(100L,z$p*40L)),identical(dim(z$U),c(100L,4L)),
            identical(dim(z$V),c(4L,z$p*40L)),length(z$rng)==626L,
            length(z$time)==40L,all(is.finite(z$U)),all(is.finite(z$V)),
            !any(is.infinite(z$X)),!any(is.nan(z$X)))
  gaps <- array(is.na(z$X),c(100L,40L,z$p))
  stopifnot(all(rowSums(matrix(aperm(gaps,c(1,3,2)),ncol=40L))==round(40*z$missing_rate)))
  invisible(TRUE)
}

# Convert the flat X matrix to the subject/feature list used by the methods.
as_method_data <- function(z) {
  X <- z$X
  blocks <- split(seq_len(ncol(X)),rep(seq_len(z$p),each=z$d))
  z$X <- lapply(seq_len(z$n), function(i) unname(lapply(blocks, function(j) X[i,j])))
  z
}
