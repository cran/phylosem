# Ensure that mat includes all cols by adding 0s for missing cols
# Used in within_tip experiments when joining predictors
expand_matrix <- function(mat, cols) {
  out <- matrix( 0, nrow = nrow(mat), ncol = length(cols) )
  #out = as.data.frame(out)
  colnames(out) = cols
  out[, colnames(mat)] <- mat
  out
}
