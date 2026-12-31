# One trusted path per private directory. A claimed but uncommitted stage
# is not retried automatically. A fresh process must replay its committed
# predecessor, or stop and reconcile the abandoned claim with the host ledger.
plain13 <- function(x) {
  if(is.environment(x) || is.function(x))return(NULL)
  if(is.list(x) && !is.data.frame(x)) {
    y <- lapply(x,plain13)
    attributes(y) <- attributes(x)
    return(y)
  }
  x
}
journal13 <- function(root,scope) {
  on <- !is.null(root)
  mem <- new.env(parent=emptyenv())
  if(on) {
    need13(is.character(root) && length(root)==1L && nzchar(root),
           "private checkpoint directory required")
    if(!dir.exists(root))dir.create(root,recursive=TRUE,mode="0700",showWarnings=FALSE)
    need13(dir.exists(root),"journal unavailable")
    root <- normalizePath(root,mustWork=TRUE)
  }
  slot <- function(stage) file.path(root,stage)
  occupied <- function(stage) exists(stage,envir=mem,inherits=FALSE) ||
     (on && file.exists(slot(stage)))
  once <- function(stage,execute,restore=identity) {
    need13(stage%in%c("owner","pre","post"),"bad journal stage")
    if(exists(stage,envir=mem,inherits=FALSE)) {
      obj <- mem[[stage]]
      need13(isTRUE(obj$done),"stage interrupted, no automatic retry")
      return(obj$value)
    }
    if(on) {
      path <- slot(stage)
      dest <- file.path(path,"committed.rds")
      if(!dir.create(path,showWarnings=FALSE,mode="0700")) {
        need13(file.exists(dest),"stage busy, interrupted or inaccessible, reconcile first")
        pack <- readRDS(dest)
        need13(is.raw(pack$payload) &&
          identical(pack$checksum,unname(tools::sha256sum(bytes=pack$payload))),
          "corrupt journal payload")
        rec <- unserialize(pack$payload)
        need13(identical(rec$scope,scope) && identical(rec$stage,stage),
               "checkpoint scope or stage mismatch")
        x <- restore(rec$value)
        mem[[stage]] <- list(done=TRUE,value=x)
        return(x)
      }
    }
    mem[[stage]] <- list(done=FALSE)
    x <- execute()
    if(on) {
      raw <- serialize(list(scope=scope,stage=stage,value=plain13(x)),NULL,version=2)
      tmp <- file.path(path,"writing.rds")
      saveRDS(list(payload=raw,checksum=unname(tools::sha256sum(bytes=raw))),
              tmp,compress=FALSE)
      need13(file.rename(tmp,dest),"cannot commit stage")
    }
    mem[[stage]] <- list(done=TRUE,value=x)
    x
  }
  if(on) {
    if(!file.exists(slot("owner")))
      need13(!length(list.files(root,all.files=TRUE,no..=TRUE)),"nonempty unowned journal")
    need13(identical(once("owner",function()scope),scope),"changed journal owner")
  }
  list(occupied=occupied,once=once)
}
