# Safe scaling that avoids division by zero and removes/handles NAs/Infs
safe_scale <- function(M, center = TRUE, scale = TRUE) {
  M <- as.matrix(M)
  # Replace Inf with NA first
  M[is.infinite(M)] <- NA_real_
  
  if (center) {
    col_means <- colMeans(M, na.rm = TRUE)
    M <- sweep(M, 2, col_means, FUN = "-")
  }
  if (scale) {
    col_sds <- apply(M, 2, sd, na.rm = TRUE)
    # replace zeros or NA sd with 1 to avoid division by zero
    col_sds[is.na(col_sds) | col_sds == 0] <- 1
    M <- sweep(M, 2, col_sds, FUN = "/")
  }
  # Replace remaining NA (e.g., columns all NA) by 0 to keep numeric matrix
  M[is.na(M)] <- 0
  return(M)
}

# Safe SVD wrapper - returns NULL or list$d on failure
safe_svd <- function(M, nu = 0, nv = 0) {
  out <- tryCatch({
    svd(M, nu = nu, nv = nv)
  }, error = function(e) {
    warning("svd failed: ", conditionMessage(e))
    return(NULL)
  })
  return(out)
}
