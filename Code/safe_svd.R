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
